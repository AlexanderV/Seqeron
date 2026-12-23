using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-TRIM-001 (B10 R3-WP5) — cutadapt adapter trimming: 3' (-a), 5' (-g), 5'/3' (-b), non-internal (X), anchored (^ / $).
// Port of cutadapt v5.2/main `src/cutadapt/_align.pyx` (Aligner.locate, PrefixComparer, SuffixComparer),
// `_match_tables.py`, `adapters.py` (SingleAdapter, Front/Back/Anywhere/NonInternal/Prefix/Suffix/Rightmost adapters,
// MultipleAdapters.match_to), `modifiers.py` (AdapterCutter.match_and_trim, --times), `parser.py` (placement restrictions)
// and `cli.py` (defaults -e 0.1, -O 3, -n 1, --overlap >= 1). All read as text from raw.githubusercontent.com.
// Oracle: tools/review/oracles/B10/adapter_trim_oracle.py (independent transcription + the worked examples of doc/guide.rst).
public static partial class SequenceAssembler
{
    /// <summary>Placement type of an adapter (cutadapt option / notation in parentheses).</summary>
    public enum AdapterType
    {
        /// <summary>Regular 3' adapter (<c>-a ADAPTER</c>): full anywhere in the read or partial at the 3' end; the adapter and all that follows is removed.</summary>
        Back,
        /// <summary>Regular 5' adapter (<c>-g ADAPTER</c>): full anywhere or partial at the 5' end; the adapter and all that precedes it is removed.</summary>
        Front,
        /// <summary>5' or 3' adapter (<c>-b ADAPTER</c>): partial at either end; removed as 5' adapter when the match starts at read base 0, else as 3' adapter.</summary>
        Anywhere,
        /// <summary>Non-internal 3' adapter (<c>-a ADAPTERX</c>): must reach the 3' end of the read, partial matches allowed, no internal match.</summary>
        NonInternalBack,
        /// <summary>Non-internal 5' adapter (<c>-g XADAPTER</c>): must start at the 5' end of the read, partial matches allowed, no internal match.</summary>
        NonInternalFront,
        /// <summary>Anchored 3' adapter (<c>-a ADAPTER$</c>): the full adapter must be a suffix of the read (indels may shift it).</summary>
        AnchoredBack,
        /// <summary>Anchored 5' adapter (<c>-g ^ADAPTER</c>): the full adapter must be a prefix of the read (indels may shift it).</summary>
        AnchoredFront,
        /// <summary>Reported only for the match of a <see cref="LinkedAdapterSpec"/> (a 5' and a 3' adapter that belong together); never a valid <see cref="AdapterSpec.Type"/>.</summary>
        Linked,
    }

    /// <summary>
    /// One adapter to search: sequence (IUPAC; <c>U</c> → <c>T</c>, <c>I</c> → <c>N</c>), placement type and optional
    /// adapter-specific overrides of the global error rate / minimum overlap (cutadapt <c>;e=</c> / <c>;min_overlap=</c>).
    /// </summary>
    /// <param name="Sequence">Adapter bases (case-insensitive).</param>
    /// <param name="Type">Placement type.</param>
    /// <param name="ErrorRate">Per-adapter maximum error rate (&lt; 1) or number of errors (≥ 1, cutadapt <c>-e 2.5</c>); <c>null</c> = global value.</param>
    /// <param name="MinOverlap">Per-adapter minimum overlap; <c>null</c> = global value. Not allowed for anchored adapters (cutadapt <c>parser.py</c>).</param>
    /// <param name="Rightmost">Prefer the rightmost occurrence (cutadapt <c>;rightmost</c>, only for regular 5'/3' adapters).</param>
    /// <param name="Name">Adapter name (FASTA identifier or <c>name=ADAPTER</c>); informational only.</param>
    /// <param name="Indels">Per-adapter <c>indels</c>/<c>noindels</c> parameter; <c>null</c> = global value.</param>
    /// <param name="Anywhere">cutadapt <c>;anywhere</c> parameter: a regular 5'/3' adapter may also match partially at the other end (the removal side stays that of its type).</param>
    public sealed record AdapterSpec(string Sequence, AdapterType Type = AdapterType.Back,
        double? ErrorRate = null, int? MinOverlap = null, bool Rightmost = false,
        string? Name = null, bool? Indels = null, bool Anywhere = false) : IAdapterSpec
    {
        /// <summary>
        /// Parses cutadapt adapter notation: for a 3' adapter <c>ADAPTER</c>, <c>ADAPTERX</c> (non-internal) or <c>ADAPTER$</c>
        /// (anchored); for a 5' adapter <c>ADAPTER</c>, <c>XADAPTER</c> or <c>^ADAPTER</c>; <c>N{5}</c> repeat notation
        /// is expanded (cutadapt <c>parser.py</c> <c>_parse_restrictions</c>, <c>expand_braces</c>).
        /// </summary>
        /// <param name="spec">Adapter text.</param>
        /// <param name="fivePrime"><c>true</c> for <c>-g</c>, <c>false</c> for <c>-a</c>.</param>
        /// <param name="errorRate">Optional per-adapter error rate.</param>
        /// <param name="minOverlap">Optional per-adapter minimum overlap.</param>
        /// <param name="rightmost">Rightmost search parameter.</param>
        /// <exception cref="ArgumentException">Thrown on a restriction that is not allowed for the adapter end.</exception>
        public static AdapterSpec Parse(string spec, bool fivePrime, double? errorRate = null, int? minOverlap = null, bool rightmost = false)
        {
            ArgumentNullException.ThrowIfNull(spec);
            string s = Regex.Replace(spec.Trim(), @"(.)\{(\d+)\}", m => new string(m.Groups[1].Value[0], int.Parse(m.Groups[2].Value, System.Globalization.CultureInfo.InvariantCulture)));
            if (s.Trim('X', 'x').Length == 0)
                throw new ArgumentException("Adapter sequence is empty", nameof(spec));
            bool frontAnchor = false, frontX = false, backAnchor = false, backX = false;
            if (s.StartsWith('^')) { frontAnchor = true; s = s[1..]; }
            if (s.Length > 0 && (s[0] == 'X' || s[0] == 'x'))
            {
                if (frontAnchor) throw new ArgumentException("You cannot use multiple placement restrictions for an adapter at the same time.", nameof(spec));
                frontX = true; s = s.TrimStart('x', 'X');
            }
            if (s.EndsWith('$')) { backAnchor = true; s = s[..^1]; }
            if (s.Length > 0 && (s[^1] == 'X' || s[^1] == 'x'))
            {
                if (backAnchor) throw new ArgumentException("You cannot use multiple placement restrictions for an adapter at the same time.", nameof(spec));
                backX = true; s = s.TrimEnd('x', 'X');
            }
            if ((frontAnchor || frontX) && (backAnchor || backX))
                throw new ArgumentException("You cannot use multiple placement restrictions for an adapter at the same time.", nameof(spec));
            if (fivePrime && (backAnchor || backX))
                throw new ArgumentException("Allowed placement restrictions for a 5' adapter are XADAPTER and ^ADAPTER", nameof(spec));
            if (!fivePrime && (frontAnchor || frontX))
                throw new ArgumentException("Allowed placement restrictions for a 3' adapter are ADAPTERX and ADAPTER$", nameof(spec));
            bool restricted = frontAnchor || frontX || backAnchor || backX;
            AdapterType type;
            if (fivePrime)
            {
                if (frontAnchor) type = AdapterType.AnchoredFront;
                else if (frontX) type = AdapterType.NonInternalFront;
                else type = AdapterType.Front;
            }
            else if (backAnchor) type = AdapterType.AnchoredBack;
            else if (backX) type = AdapterType.NonInternalBack;
            else type = AdapterType.Back;
            if ((frontAnchor || backAnchor) && minOverlap.HasValue)
                throw new ArgumentException("Setting a minimum overlap for anchored adapters is not possible because anchored adapters always need to match in full.", nameof(minOverlap));
            if (rightmost && restricted)
                throw new ArgumentException("'rightmost' only allowed with regular 5' and 3' adapters", nameof(rightmost));
            return new AdapterSpec(s, type, errorRate, minOverlap, rightmost);
        }
    }

    /// <summary>
    /// One adapter match (cutadapt <c>SingleMatch</c>): the read interval <c>[ReadStart, ReadStop)</c> and the adapter interval
    /// <c>[AdapterStart, AdapterStop)</c> that were aligned, with the alignment score (+1 match, −1 mismatch, −2 indel) and error count.
    /// </summary>
    /// <param name="AdapterIndex">Index of the adapter in the input list.</param>
    /// <param name="Type">Placement type used.</param>
    /// <param name="Removed5Prime"><c>true</c> when the part before the match was removed (5' adapter), <c>false</c> when the part after it was.</param>
    /// <param name="ReadStart">Start of the aligned read part (in the read the round searched).</param>
    /// <param name="ReadStop">End (exclusive) of the aligned read part.</param>
    /// <param name="AdapterStart">First aligned adapter base.</param>
    /// <param name="AdapterStop">Adapter end (exclusive) of the aligned part.</param>
    /// <param name="Score">Alignment score.</param>
    /// <param name="Errors">Mismatches + indels in the alignment.</param>
    /// <param name="Parts">Only for <see cref="AdapterType.Linked"/> (cutadapt <c>LinkedMatch</c>): the 5' match (when found) and the 3' match (when found), each with
    /// coordinates in the sequence it was searched in (the 3' adapter is searched in the read after the 5' adapter was removed); then <c>ReadStart/ReadStop</c>
    /// is cutadapt's <c>retained_adapter_interval</c> (5' match start .. end of the 3' match, in the searched read), <c>AdapterStart = 0</c>, <c>AdapterStop</c> the
    /// aligned adapter bases of both adapters and <c>Score</c>/<c>Errors</c> the sums. <c>null</c> for single adapters.</param>
    public readonly record struct AdapterMatch(int AdapterIndex, AdapterType Type, bool Removed5Prime,
        int ReadStart, int ReadStop, int AdapterStart, int AdapterStop, int Score, int Errors,
        IReadOnlyList<AdapterMatch>? Parts = null);

    /// <summary>Result of <see cref="TrimAdapters"/> for one read.</summary>
    /// <param name="Sequence">Read after the <see cref="AdapterAction"/> (input letter case kept except for <see cref="AdapterAction.Lowercase"/>; possibly empty).
    /// With <see cref="ReverseComplemented"/> it is derived from the reverse-complemented read.</param>
    /// <param name="Matches">Matches of the rounds that found an adapter (at most <c>times</c>), in order.</param>
    /// <param name="ReverseComplemented"><c>true</c> when <c>--revcomp</c> found the better match on the reverse-complemented read and <paramref name="Sequence"/> derives from it.</param>
    public sealed record AdapterTrimmedRead(string Sequence, IReadOnlyList<AdapterMatch> Matches, bool ReverseComplemented = false);

    /// <summary>cutadapt <c>--action</c> (<c>modifiers.py</c> <c>AdapterCutter</c>): what is done with a read in which an adapter was found.</summary>
    public enum AdapterAction
    {
        /// <summary>Remove the adapter and the sequence on the adapter's side (cutadapt default).</summary>
        Trim,
        /// <summary>Leave the reads unchanged, only report matches (<c>--action=none</c>); all <c>times</c> rounds are still searched on the progressively trimmed copy, as cutadapt does.</summary>
        None,
        /// <summary>Like <see cref="Trim"/> but keep the adapter itself (linked adapters: both adapters); not combinable with <c>times</c> &gt; 1.</summary>
        Retain,
        /// <summary>Replace the part that <see cref="Trim"/> would remove by <c>N</c>.</summary>
        Mask,
        /// <summary>Lower-case the part that <see cref="Trim"/> would remove, upper-case the rest (the whole read is upper-cased first, also when nothing matches).</summary>
        Lowercase,
        /// <summary>Keep only the aligned read part of the adapter match (cutadapt 4.9 <c>crop</c>); not combinable with <c>times</c> &gt; 1 or linked adapters.</summary>
        Crop,
    }

    /// <summary>An adapter specification accepted by <see cref="TrimAdapters"/>: <see cref="AdapterSpec"/> or <see cref="LinkedAdapterSpec"/>.</summary>
    public interface IAdapterSpec
    {
        /// <summary>Adapter name, or <c>null</c>.</summary>
        string? Name { get; }
    }

    /// <summary>
    /// Linked adapter (cutadapt <c>LinkedAdapter</c>, <c>-a A...B</c> / <c>-g A...B</c>): a 5' adapter followed by a 3' adapter that is searched in the
    /// read after the 5' adapter was removed. A required adapter that is not found rejects the whole match (read untouched); the match also fails when
    /// the 5' adapter is missing and the 3' adapter is missing.
    /// </summary>
    /// <param name="Front">5' adapter (type Front, NonInternalFront or AnchoredFront).</param>
    /// <param name="Back">3' adapter (type Back, NonInternalBack or AnchoredBack).</param>
    /// <param name="FrontRequired">The 5' adapter must be found (<c>-g</c>, anchored/non-internal, <c>;required</c>).</param>
    /// <param name="BackRequired">The 3' adapter must be found.</param>
    /// <param name="Name">Name (FASTA identifier or <c>name=</c> of the 5' part).</param>
    public sealed record LinkedAdapterSpec(AdapterSpec Front, AdapterSpec Back, bool FrontRequired, bool BackRequired, string? Name = null) : IAdapterSpec;

    /// <summary>
    /// Removes adapters from reads exactly as cutadapt does: every adapter is aligned semi-globally to the read
    /// (error-tolerant: mismatches and indels, IUPAC wildcards in the adapter, partial occurrences at the allowed end of at least
    /// <paramref name="minOverlap"/> adapter bases, error rate = errors / aligned adapter length ≤ <paramref name="errorRate"/>), the best
    /// adapter (highest score, then fewest errors, then first in the list) is removed, and up to <paramref name="times"/> rounds are
    /// run on the remaining read (<c>--times</c>).
    /// </summary>
    /// <remarks>
    /// <para>Adapter types: see <see cref="AdapterType"/>; for a 3' adapter the match and the sequence after it are removed, for a 5'
    /// adapter the match and the sequence before it. Alignment (<c>_align.pyx</c> <c>Aligner.locate</c>): maximise the score under the
    /// error-rate constraint, tie → fewest errors, tie → leftmost start; the leftmost occurrence is found unless
    /// <see cref="AdapterSpec.Rightmost"/>. <c>N</c> in the adapter is a wildcard that is not counted in the length used for the error
    /// rate; reads are compared upper-case; a read <c>N</c> or other IUPAC code only matches an adapter <c>N</c> unless
    /// <paramref name="readWildcards"/>. With <paramref name="adapterWildcards"/> = false (cutadapt <c>-N</c>) bases are compared as
    /// upper-cased ASCII characters. Without <paramref name="indels"/> (<c>--no-indels</c>) the alignment is gap-free.</para>
    /// <para>cutadapt's k-mer pre-filter (<c>kmer_heuristic.py</c>, <paramref name="kmerHeuristic"/>, default on) is ported: it is not exact, so the real
    /// tool also skips a few alignable reads (see <c>AdapterKmerFilter</c>); cutadapt's adapter index for more than five anchored
    /// adapters (two or more <c>-g ^…</c> or <c>-a …$</c> adapters; the tool's default, <c>--no-index</c> switches it off) is <paramref name="adapterIndex"/> (default on): it
    /// changes results (the score is the number of matching bases, an affix claimed by two adapters with the same number of matches is not trimmed, indexed adapters
    /// are searched last). Linked adapters (<see cref="LinkedAdapterSpec"/>, <c>-a A...B</c>), <c>--revcomp</c>
    /// (<paramref name="reverseComplement"/>), <c>--action</c> trim/retain/mask/lowercase/crop/none and cutadapt's adapter notation incl.
    /// <c>file:</c> lists (<see cref="ParseAdapters"/>) are supported. Not part of the adapter cutter itself: the read filters (<c>--discard-trimmed</c>/<c>--discard-untrimmed</c>, <c>-m/-M/--max-n</c>), the paired-end options (<c>-A/-G/-B</c>, <c>--pair-adapters</c>, <c>--pair-filter</c>, <c>--interleaved</c>) and the modifier order of the whole tool live in <see cref="RunCutadaptPipeline"/> (<c>Quality_Trimming.md</c>), as does demultiplexing.</para>
    /// </remarks>
    /// <param name="reads">Read sequences.</param>
    /// <param name="adapters">Adapters (<see cref="AdapterSpec"/> or <see cref="LinkedAdapterSpec"/>); only the best match per round is removed.</param>
    /// <param name="errorRate">Global maximum error rate (cutadapt <c>-e</c>, default 0.1); a value ≥ 1 is a number of errors, converted per adapter to a rate by the number of non-N adapter bases.</param>
    /// <param name="minOverlap">Global minimum overlap (cutadapt <c>-O</c>, default 3, at least 1); ignored for anchored adapters.</param>
    /// <param name="times">Maximum rounds per read (cutadapt <c>--times</c>, default 1).</param>
    /// <param name="indels">Allow insertions/deletions (cutadapt default; <c>false</c> = <c>--no-indels</c>).</param>
    /// <param name="adapterWildcards">Interpret IUPAC codes in the adapters (default; <c>false</c> = <c>-N</c>).</param>
    /// <param name="readWildcards">Interpret IUPAC codes in the reads (<c>--match-read-wildcards</c>).</param>
    /// <param name="action">What to do with a found adapter (cutadapt <c>--action</c>).</param>
    /// <param name="reverseComplement">Search both the read and its reverse complement (cutadapt <c>--revcomp</c>); when the reverse complement gives the higher total match score it is trimmed and returned.</param>
    /// <param name="kmerHeuristic">Apply cutadapt's k-mer pre-filter before every alignment (default, as the real tool); <c>false</c> = the plain aligner.</param>
    /// <param name="adapterIndex">Use cutadapt's index for anchored adapters without wildcards and with at most three errors (default, as the tool; <c>false</c> = <c>--no-index</c>).</param>
    /// <param name="cutadapt44Index">Build the index as cutadapt 4.4 does (only above five anchored adapters, at most two errors, an ambiguous affix goes to the first adapter).</param>
    /// <returns>One result per read, in input order (empty reads are kept, as cutadapt does without <c>-m</c>).</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="reads"/> or <paramref name="adapters"/> is null.</exception>
    /// <exception cref="ArgumentException">Thrown on <see cref="AdapterAction.Retain"/>/<see cref="AdapterAction.Crop"/> with <paramref name="times"/> &gt; 1, <see cref="AdapterAction.Crop"/> when a linked adapter matches, an empty adapter, a non-IUPAC adapter character (when wildcards are on), an all-<c>N</c> adapter, a non-ASCII read, or a per-adapter minimum overlap on an anchored adapter.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="errorRate"/> &lt; 0, <paramref name="minOverlap"/> &lt; 1 or <paramref name="times"/> &lt; 1.</exception>
    public static IReadOnlyList<AdapterTrimmedRead> TrimAdapters(
        IReadOnlyList<string> reads,
        IReadOnlyList<IAdapterSpec> adapters,
        double errorRate = 0.1,
        int minOverlap = 3,
        int times = 1,
        bool indels = true,
        bool adapterWildcards = true,
        bool readWildcards = false,
        AdapterAction action = AdapterAction.Trim,
        bool reverseComplement = false,
        bool kmerHeuristic = true,
        bool adapterIndex = true,
        bool cutadapt44Index = false)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(adapters);
        ArgumentOutOfRangeException.ThrowIfLessThan(times, 1);
        var compiled = CompileAdapters(adapters, errorRate, minOverlap, indels, adapterWildcards, readWildcards, kmerHeuristic, adapterIndex, cutadapt44Index: cutadapt44Index);
        // cutadapt modifiers.py AdapterCutter.__init__ / adapters.py LinkedMatch (no rstart for crop)
        if (action is AdapterAction.Retain or AdapterAction.Crop && times > 1)
            throw new ArgumentException("'retain' and 'crop' cannot be combined with times > 1");

        var result = new List<AdapterTrimmedRead>(reads.Count);
        foreach (var read in reads)
        {
            ArgumentNullException.ThrowIfNull(read);
            var forward = RunRounds(compiled, read, times, action);
            if (!reverseComplement)
            {
                result.Add(new AdapterTrimmedRead(forward.Sequence, forward.Matches));
                continue;
            }

            // modifiers.py ReverseComplementer: independent search on both orientations, the higher total score wins (ties: original)
            var reverse = RunRounds(compiled, ReverseComplementKeepCase(read), times, action);
            bool useReverse = reverse.Matches.Sum(m => m.Score) > forward.Matches.Sum(m => m.Score);
            var chosen = useReverse ? reverse : forward;
            result.Add(new AdapterTrimmedRead(chosen.Sequence, chosen.Matches, useReverse));
        }

        return result;
    }

    // dnaio SequenceRecord.reverse_complement (_conversions.h NUCLEOTIDE_COMPLEMENTS): IUPAC-aware, U -> A, letter case kept.
    // The complement itself is the canonical Core helper (which upper-cases), only the case is restored.
    private static string ReverseComplementKeepCase(string read)
    {
        var buffer = new char[read.Length];
        for (int i = 0; i < read.Length; i++)
        {
            char c = read[read.Length - 1 - i];
            char comp = Seqeron.Genomics.Core.SequenceExtensions.GetComplementBase(c);
            buffer[i] = char.IsAsciiLetterLower(c) ? SequenceCase.ToLowerAscii(comp) : comp;
        }

        return new string(buffer);
    }

    // modifiers.py AdapterCutter.match_and_trim
    private static (string Sequence, List<AdapterMatch> Matches) RunRounds(ICompiledAdapter[] adapters, string read, int times, AdapterAction action)
    {
        var (sequence, matches, _, _) = RunRoundsWithInterval(adapters, read, times, action);
        return (sequence, matches);
    }

    // as RunRounds, additionally the interval [Start, Stop) of the input read that the returned sequence is a copy of (the whole read for
    // the actions that keep the length: none, mask, lowercase), so that a quality string can be cut identically (R19d, cutadapt pipeline).
    private static (string Sequence, List<AdapterMatch> Matches, int Start, int Stop) RunRoundsWithInterval(
        ICompiledAdapter[] adapters, string read, int times, AdapterAction action, List<string>? searched = null)
    {
        if (action == AdapterAction.Lowercase)
            read = SequenceCase.ToUpperAscii(read);
        string current = read;
        var matches = new List<AdapterMatch>();
        RoundMatch last = default;
        int start = 0, lastLength = 0, rawStart = 0, rawLength = 0;
        for (int round = 0; round < times; round++)
        {
            var match = BestRound(adapters, current);
            if (match is null)
                break;
            last = match.Value;
            matches.Add(last.Match);
            searched?.Add(current);
            // adapters.py remainder(): starts add up, the length is that of the last round
            start += last.RemStart;
            lastLength = last.RemStop - last.RemStart;
            var (from0, to0) = last.Unclamped ?? (last.RemStart, last.RemStop);
            rawStart += from0;
            rawLength = to0 - from0;
            current = current[last.RemStart..last.RemStop];
        }

        if (matches.Count == 0)
            return (read, matches, 0, read.Length);
        int stop = start + lastLength;
        int from = 0, to = read.Length;
        string sequence;
        switch (action)
        {
            case AdapterAction.Trim:
                sequence = current; from = start; to = stop;
                break;
            case AdapterAction.Retain:
                sequence = read.Substring(last.RetStart, last.RetStop - last.RetStart); from = last.RetStart; to = last.RetStop;
                break;
            case AdapterAction.Mask:
                {
                    // modifiers.py masked_read with Python's slicing (an index match longer than the read makes the masked read longer)
                    int rawStop = rawStart + rawLength, a = Math.Min(rawStart, read.Length), b = rawStop < 0 ? Math.Max(0, read.Length + rawStop) : Math.Min(rawStop, read.Length);
                    sequence = new StringBuilder().Append('N', rawStart).Append(read, a, Math.Max(0, b - a)).Append('N', Math.Max(0, read.Length - rawStop)).ToString();
                }
                break;
            case AdapterAction.Lowercase:
                sequence = new StringBuilder().Append(SequenceCase.ToLowerAscii(read[..start])).Append(SequenceCase.ToUpperAscii(read[start..stop])).Append(SequenceCase.ToLowerAscii(read[stop..])).ToString();
                break;
            case AdapterAction.Crop when last.Match.Type == AdapterType.Linked:
                throw new ArgumentException("Linked adapters do not work in combination with the 'crop' action (cutadapt: LinkedMatch has no rstart)");
            case AdapterAction.Crop:
                sequence = read.Substring(last.Match.ReadStart, last.Match.ReadStop - last.Match.ReadStart); from = last.Match.ReadStart; to = last.Match.ReadStop;
                break;
            default:
                sequence = read;
                break;
        }

        return (sequence, matches, from, to);
    }

    /// <summary>
    /// Finds the best-matching adapter in one read without trimming (cutadapt <c>MultipleAdapters.match_to</c>): highest score,
    /// then fewest errors, then the first adapter. Parameters as <see cref="TrimAdapters(IReadOnlyList{string}, IReadOnlyList{IAdapterSpec}, double, int, int, bool, bool, bool, AdapterAction, bool, bool, bool, bool)"/>.
    /// </summary>
    /// <returns>The match, or <c>null</c> when no adapter fits the minimum overlap and error-rate constraints.</returns>
    public static AdapterMatch? FindAdapterMatch(
        string read,
        IReadOnlyList<IAdapterSpec> adapters,
        double errorRate = 0.1,
        int minOverlap = 3,
        bool indels = true,
        bool adapterWildcards = true,
        bool readWildcards = false,
        bool kmerHeuristic = true,
        bool adapterIndex = true,
        bool cutadapt44Index = false)
    {
        ArgumentNullException.ThrowIfNull(read);
        ArgumentNullException.ThrowIfNull(adapters);
        return BestRound(CompileAdapters(adapters, errorRate, minOverlap, indels, adapterWildcards, readWildcards, kmerHeuristic, adapterIndex, cutadapt44Index: cutadapt44Index), read)?.Match;
    }

    private static RoundMatch? BestRound(ICompiledAdapter[] adapters, string read)
    {
        RoundMatch? best = null;
        for (int i = 0; i < adapters.Length; i++)
        {
            var match = adapters[i].MatchRound(read, i);
            if (match is null)
                continue;
            if (best is null || match.Value.Match.Score > best.Value.Match.Score
                || (match.Value.Match.Score == best.Value.Match.Score && match.Value.Match.Errors < best.Value.Match.Errors))
                best = match;
        }

        return best;
    }

    private static ICompiledAdapter[] CompileAdapters(IReadOnlyList<IAdapterSpec> adapters, double errorRate, int minOverlap,
        bool indels, bool adapterWildcards, bool readWildcards, bool kmerHeuristic, bool adapterIndex = false, bool cutadapt44Scores = false, bool cutadapt44Index = false)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(errorRate);
        if (double.IsNaN(errorRate))
            throw new ArgumentOutOfRangeException(nameof(errorRate), "NaN");
        // cutadapt cli.py: "The overlap must be at least 1."
        ArgumentOutOfRangeException.ThrowIfLessThan(minOverlap, 1);
        CompiledAdapter Single(AdapterSpec spec)
        {
            bool anchored = spec.Type is AdapterType.AnchoredBack or AdapterType.AnchoredFront;
            if (spec.Type == AdapterType.Linked)
                throw new ArgumentException("AdapterType.Linked is only a match type; use LinkedAdapterSpec.");
            if (anchored && spec.MinOverlap.HasValue)
                throw new ArgumentException("A minimum overlap cannot be set for an anchored adapter.");
            if (spec.Rightmost && spec.Type is not (AdapterType.Back or AdapterType.Front))
                throw new ArgumentException("'rightmost' only allowed with regular 5' and 3' adapters");
            double e = spec.ErrorRate ?? errorRate;
            ArgumentOutOfRangeException.ThrowIfNegative(e);
            return new CompiledAdapter(spec, e, spec.MinOverlap ?? minOverlap, spec.Indels ?? indels, adapterWildcards, readWildcards, kmerHeuristic) { LegacyScores = cutadapt44Scores };
        }

        CompiledLinked CompileLinked(LinkedAdapterSpec linked)
        {
            if (linked.Front is null || linked.Back is null)
                throw new ArgumentException("linked adapter part is null");
            if (linked.Front.Type is not (AdapterType.Front or AdapterType.NonInternalFront or AdapterType.AnchoredFront)
                || linked.Back.Type is not (AdapterType.Back or AdapterType.NonInternalBack or AdapterType.AnchoredBack))
                throw new ArgumentException("A linked adapter needs a 5' adapter (Front, NonInternalFront, AnchoredFront) followed by a 3' adapter (Back, NonInternalBack, AnchoredBack).");
            return new CompiledLinked(Single(linked.Front), Single(linked.Back), linked.FrontRequired, linked.BackRequired);
        }

        var compiled = new ICompiledAdapter[adapters.Count];
        for (int i = 0; i < compiled.Length; i++)
        {
            compiled[i] = adapters[i] switch
            {
                AdapterSpec single => Single(single),
                LinkedAdapterSpec linked => CompileLinked(linked),
                null => throw new ArgumentNullException(nameof(adapters), "adapter is null"),
                _ => throw new ArgumentException("Unknown adapter specification type.", nameof(adapters)),
            };
        }

        return adapterIndex ? RegroupIntoIndexedAdapters(compiled, cutadapt44Index) : compiled;
    }

    /// <summary>A match with the part of the searched read it leaves (<c>remainder_interval</c>) and the span <c>--action=retain</c> keeps (<c>retained_adapter_interval</c>).</summary>
    private readonly record struct RoundMatch(AdapterMatch Match, int RemStart, int RemStop, int RetStart, int RetStop)
    {
        /// <summary>Set for an index match longer than the read (cutadapt's unclamped <c>remainder_interval</c>, which <c>--action=mask</c> uses): start beyond the read, or a negative stop.</summary>
        public (int Start, int Stop)? Unclamped { get; init; }
    }

    private interface ICompiledAdapter
    {
        RoundMatch? MatchRound(string read, int index);
    }

    // adapters.py LinkedAdapter.match_to / LinkedMatch
    private sealed class CompiledLinked : ICompiledAdapter
    {
        private readonly CompiledAdapter _front, _back;
        private readonly bool _frontRequired, _backRequired;

        public CompiledAdapter Front => _front;
        public CompiledAdapter Back => _back;

        public CompiledLinked(CompiledAdapter front, CompiledAdapter back, bool frontRequired, bool backRequired)
        {
            _front = front; _back = back; _frontRequired = frontRequired; _backRequired = backRequired;
        }

        public RoundMatch? MatchRound(string read, int index)
        {
            var fm = _front.MatchTo(read, index);
            if (_frontRequired && fm is null)
                return null;
            int offset = fm?.ReadStop ?? 0;
            string rest = fm is null ? read : read.Substring(offset);
            var bm = _back.MatchTo(rest, index);
            if (bm is null && (_backRequired || fm is null))
                return null;
            var parts = new List<AdapterMatch>(2);
            int score = 0, errors = 0, aligned = 0;
            if (fm is { } f) { parts.Add(f); score += f.Score; errors += f.Errors; aligned += f.AdapterStop - f.AdapterStart; }
            if (bm is { } b) { parts.Add(b); score += b.Score; errors += b.Errors; aligned += b.AdapterStop - b.AdapterStart; }
            int retStart = fm?.ReadStart ?? 0;
            int retStop = bm is { } bb ? bb.ReadStop + offset : read.Length;
            var match = new AdapterMatch(index, AdapterType.Linked, false, retStart, retStop, 0, aligned, score, errors, parts);
            return new RoundMatch(match, offset, bm is { } b2 ? offset + b2.ReadStart : read.Length, retStart, retStop);
        }
    }

    // ---- cutadapt _match_tables.py -------------------------------------------------------------------------------
    private static readonly byte[] AdapterAcgtTable = BuildAcgtTable();
    private static readonly byte[] AdapterIupacTable = BuildIupacTable();

    private static byte[] BuildAcgtTable()
    {
        var t = new byte[256];
        Array.Fill(t, (byte)0x80);
        foreach (var (c, v) in new[] { ('A', 1), ('C', 2), ('G', 4), ('T', 8), ('U', 8) })
        {
            t[c] = (byte)v;
            t[SequenceCase.ToLowerAscii(c)] = (byte)v;
        }

        return t;
    }

    private static byte[] BuildIupacTable()
    {
        const int A = 1, C = 2, G = 4, T = 8;
        var t = new byte[256];
        void Set(char c, int v) { t[c] = (byte)v; t[SequenceCase.ToLowerAscii(c)] = (byte)v; }
        Set('X', 0); Set('A', A); Set('C', C); Set('G', G); Set('T', T); Set('U', T);
        Set('R', A | G); Set('Y', C | T); Set('S', G | C); Set('W', A | T); Set('K', G | T); Set('M', A | C);
        Set('B', C | G | T); Set('D', A | G | T); Set('H', A | C | T); Set('V', A | C | G);
        Set('N', A | C | G | (T + 0x80));
        return t;
    }

    private static byte[] AdapterTranslate(string s, byte[] table)
    {
        var r = new byte[s.Length];
        for (int i = 0; i < s.Length; i++)
        {
            if (s[i] > 127)
                throw new ArgumentException("String must contain only ASCII characters");
            r[i] = table[s[i]];
        }

        return r;
    }

    // reference as-is (cutadapt: reference.encode('ascii'); SingleAdapter has already upper-cased it)
    private static byte[] AdapterUpperNot(string s) => AdapterTranslate(s, IdentityTable);

    private static readonly byte[] IdentityTable = Enumerable.Range(0, 256).Select(i => (byte)i).ToArray();

    private static byte[] AdapterUpper(string s)
    {
        var r = new byte[s.Length];
        for (int i = 0; i < s.Length; i++)
        {
            char c = s[i];
            if (c > 127)
                throw new ArgumentException("String must contain only ASCII characters");
            r[i] = (byte)(c >= 'a' && c <= 'z' ? c - 32 : c);
        }

        return r;
    }

    // ---- cutadapt adapters.py (SingleAdapter and subclasses) ----------------------------------------------------
    private sealed class CompiledAdapter : ICompiledAdapter
    {
        private const int RefStart = 1, QueryStart = 2, RefEnd = 4, QueryStop = 8;
        private readonly AdapterSpec _spec;
        private readonly string _sequence;
        private readonly double _maxErrorRate;
        private readonly int _minOverlap;
        private readonly bool _indels, _adapterWildcards, _readWildcards;
        private readonly int _flags;
        private readonly bool _prefixOrSuffixComparer;
        private CutadaptAligner? _forward, _reversed;
        private readonly AdapterKmerFilter? _kmerFilter;

        public CompiledAdapter(AdapterSpec spec, double maxErrors, int minOverlap, bool indels, bool adapterWildcards, bool readWildcards, bool kmerHeuristic)
        {
            _spec = spec;
            _sequence = SequenceCase.ToUpperAscii(spec.Sequence ?? throw new ArgumentNullException(nameof(spec))).Replace('U', 'T').Replace('I', 'N');
            if (_sequence.Length == 0)
                throw new ArgumentException("Adapter sequence is empty");
            int nCount = _sequence.Count(c => c == 'N');
            if (maxErrors >= 1 && nCount != _sequence.Length)
                maxErrors /= _sequence.Length - nCount;
            _maxErrorRate = maxErrors;
            bool anchored = spec.Type is AdapterType.AnchoredBack or AdapterType.AnchoredFront;
            _minOverlap = anchored ? _sequence.Length : Math.Min(minOverlap, _sequence.Length);
            if (adapterWildcards)
                foreach (char c in _sequence)
                    if ("ABCDGHKMNRSTUVWXY".IndexOf(c) < 0)
                        throw new ArgumentException($"Character '{c}' in adapter sequence '{_sequence}' is not a valid IUPAC code. Use only characters 'ABCDGHIKMNRSTUVWXY'.");
            _adapterWildcards = adapterWildcards && _sequence.Any(c => "ACGT".IndexOf(c) < 0);
            _readWildcards = readWildcards;
            _indels = indels;
            // cutadapt adapters.py `Where`
            _flags = spec.Type switch
            {
                AdapterType.Back => spec.Anywhere ? 15 : QueryStart | QueryStop | RefEnd,
                AdapterType.Front => spec.Anywhere ? 15 : QueryStart | QueryStop | RefStart,
                AdapterType.Anywhere => 15,
                AdapterType.NonInternalBack => QueryStart | RefEnd,
                AdapterType.NonInternalFront => RefStart | QueryStop,
                AdapterType.AnchoredBack => QueryStart,
                AdapterType.AnchoredFront => QueryStop,
                _ => throw new ArgumentOutOfRangeException(nameof(spec)),
            };
            _prefixOrSuffixComparer = anchored && !indels;
            if (_adapterWildcards && _sequence.Count(c => c == 'N') == _sequence.Length)
                throw new ArgumentException("Cannot have only N wildcards in the sequence");
            if (kmerHeuristic)
                _kmerFilter = BuildKmerFilter();
        }

        // adapters.py `_kmer_finder` of every SingleAdapter subclass (anchored adapters without indels use PrefixComparer/SuffixComparer: MockKmerFinder);
        // the rightmost classes search the reversed adapter in the reversed read
        private AdapterKmerFilter? BuildKmerFilter()
        {
            bool force = _spec.Anywhere && _spec.Type is AdapterType.Back or AdapterType.Front;
            if (_prefixOrSuffixComparer)
                return null;
            (string seq, bool back, bool front, bool inner) = _spec.Type switch
            {
                AdapterType.Back => (_spec.Rightmost ? Reverse(_sequence) : _sequence, true, force, true),
                AdapterType.Front => (_spec.Rightmost ? Reverse(_sequence) : _sequence, force, true, true),
                AdapterType.Anywhere => (_sequence, true, true, true),
                AdapterType.NonInternalBack or AdapterType.AnchoredBack => (_sequence, true, false, false),
                AdapterType.NonInternalFront or AdapterType.AnchoredFront => (_sequence, false, true, false),
                _ => throw new InvalidOperationException("Unknown adapter type"),
            };
            return AdapterKmerFilter.Create(seq, _minOverlap, _maxErrorRate, back, front, inner, _adapterWildcards, _readWildcards);
        }

        public string Sequence => _sequence;
        public bool LegacyScores { get; init; }
        public double MaxErrorRate => _maxErrorRate;
        public bool Indels => _indels;

        // adapters.py IndexedAdapters._accept: an anchored adapter of the given type without wildcards and with at most 2 errors
        public bool IsIndexable(AdapterType anchoredType, int maxErrors)
            => _spec.Type == anchoredType && !_spec.Anywhere && !_spec.Rightmost && !_readWildcards && !_adapterWildcards
                && (int)(_sequence.Length * _maxErrorRate) <= maxErrors;

        public AdapterType Type => _spec.Type;
        public bool HasWildcards => _adapterWildcards;
        public int MinimumOverlap => _minOverlap;
        public bool Rightmost => _spec.Rightmost;
        /// <summary>cutadapt <c>Aligner.effective_length</c>: without the N wildcards when the adapter has wildcards.</summary>
        public int EffectiveLength => _adapterWildcards ? _sequence.Length - _sequence.Count(c => c == 'N') : _sequence.Length;

        public RoundMatch? MatchRound(string read, int index)
        {
            var m = MatchTo(read, index);
            if (m is null)
                return null;
            var v = m.Value;
            if (v.Removed5Prime)
                return new RoundMatch(v, v.ReadStop, read.Length, v.ReadStart, read.Length);
            return new RoundMatch(v, 0, v.ReadStart, 0, v.ReadStop);
        }

        public AdapterMatch? MatchTo(string read, int index)
        {
            (int, int, int, int, int, int)? alignment;
            if (_kmerFilter is not null && !_kmerFilter.KmersPresent(_spec.Rightmost ? Reverse(read) : read))
                return null;
            bool front = _spec.Type is AdapterType.Front or AdapterType.NonInternalFront or AdapterType.AnchoredFront;
            if (_spec.Rightmost)
            {
                // RightmostFront/BackAdapter: reversed adapter and read with the opposite end flags
                string rev = Reverse(read);
                int reversedFlags = _spec.Type == AdapterType.Front ? QueryStart | QueryStop | RefEnd : QueryStart | QueryStop | RefStart;
                var a = LocateAligned(Reverse(_sequence), rev, _spec.Anywhere ? 15 : reversedFlags);
                if (a is null)
                    return null;
                var (rs, re, qs, qe, sc, er) = a.Value;
                int len = _sequence.Length;
                alignment = (len - re, len - rs, read.Length - qe, read.Length - qs, sc, er);
            }
            else
            {
                alignment = LocateAligned(_sequence, read, _flags);
                if (alignment is null)
                    return null;
            }

            var (astart, astop, rstart, rstop, score, errors) = alignment.Value;
            bool removeBefore = _spec.Type == AdapterType.Anywhere ? rstart == 0 : front;
            return new AdapterMatch(index, _spec.Type, removeBefore, rstart, rstop, astart, astop, score, errors);
        }

        private (int, int, int, int, int, int)? LocateAligned(string reference, string query, int flags)
        {
            if (_prefixOrSuffixComparer)
            {
                if (_spec.Type == AdapterType.AnchoredFront)
                    return PrefixCompare(reference, query);
                var r = PrefixCompare(Reverse(reference), Reverse(query));
                if (r is null)
                    return null;
                var (_, length, _, _, score, errors) = r.Value;
                return (reference.Length - length, reference.Length, query.Length - length, query.Length, score, errors);
            }

            // Aligner state is per-call (locate allocates its own DP column), so the compiled aligners are shared.
            CutadaptAligner aligner;
            if (_spec.Rightmost)
                aligner = _reversed ??= new CutadaptAligner(reference, _maxErrorRate, flags, _adapterWildcards, _readWildcards, _indels ? 1 : 100000, _minOverlap) { LegacyScores = LegacyScores };
            else
                aligner = _forward ??= new CutadaptAligner(reference, _maxErrorRate, flags, _adapterWildcards, _readWildcards, _indels ? 1 : 100000, _minOverlap) { LegacyScores = LegacyScores };
            return aligner.Locate(query);
        }

        // _align.pyx PrefixComparer.locate
        private (int, int, int, int, int, int)? PrefixCompare(string reference, string query)
        {
            int m = reference.Length;
            int effective = m;
            if (_adapterWildcards)
                effective -= reference.Count(c => c == 'N');
            int maxK = (int)(_maxErrorRate * effective);
            byte[] r, q;
            bool ascii = false;
            if (_adapterWildcards) r = AdapterTranslate(reference, AdapterIupacTable);
            else if (_readWildcards) r = AdapterTranslate(reference, AdapterAcgtTable);
            else r = AdapterUpper(reference);
            if (_readWildcards) q = AdapterTranslate(query, AdapterIupacTable);
            else if (_adapterWildcards) q = AdapterTranslate(query, AdapterAcgtTable);
            else { q = AdapterUpper(query); ascii = true; }
            int length = Math.Min(m, query.Length);
            int errors = 0;
            for (int i = 0; i < length; i++)
                if (ascii ? r[i] != q[i] : (r[i] & q[i]) == 0)
                    errors++;
            if (errors > maxK || length < _minOverlap)
                return null;
            return (0, length, 0, length, (length - errors) - errors, errors);
        }

        private static string Reverse(string s)
        {
            var a = s.ToCharArray();
            Array.Reverse(a);
            return new string(a);
        }
    }

    // ---- cutadapt _align.pyx Aligner.locate ----------------------------------------------------------------------
    private sealed class CutadaptAligner
    {
        private const int MatchScore = 1, MismatchScore = -1, InsertionScore = -2, DeletionScore = -2;
        private readonly byte[] _ref;
        private readonly int _m;
        private readonly double _maxErrorRate;
        private readonly bool _startInRef, _startInQuery, _stopInRef, _stopInQuery, _wildcardRef, _wildcardQuery;
        private readonly int _indelCost, _minOverlap, _effectiveLength;
        private readonly int[] _nCounts;

        /// <summary>cutadapt 4.4 <c>_align.pyx</c>: the first column scores 0, so leading adapter deletions cost an error but no score (5.x: <c>i * DELETION_SCORE</c>).</summary>
        public bool LegacyScores { get; init; }

        public CutadaptAligner(string reference, double maxErrorRate, int flags, bool wildcardRef, bool wildcardQuery, int indelCost, int minOverlap)
        {
            _maxErrorRate = maxErrorRate;
            _startInRef = (flags & 1) != 0;
            _startInQuery = (flags & 2) != 0;
            _stopInRef = (flags & 4) != 0;
            _stopInQuery = (flags & 8) != 0;
            _wildcardRef = wildcardRef;
            _wildcardQuery = wildcardQuery;
            _indelCost = indelCost;
            _minOverlap = minOverlap;
            _m = reference.Length;
            _nCounts = new int[_m + 1];
            int nc = 0;
            for (int i = 0; i < _m; i++)
            {
                _nCounts[i] = nc;
                if (reference[i] is 'n' or 'N')
                    nc++;
            }

            _nCounts[_m] = nc;
            _effectiveLength = _m;
            if (wildcardRef)
            {
                _effectiveLength = _m - nc;
                if (_effectiveLength == 0)
                    throw new ArgumentException("Cannot have only N wildcards in the sequence");
                _ref = AdapterTranslate(reference, AdapterIupacTable);
            }
            else if (wildcardQuery)
                _ref = AdapterTranslate(reference, AdapterAcgtTable);
            else
                _ref = AdapterUpperNot(reference);
        }

        public (int, int, int, int, int, int)? Locate(string query)
        {
            byte[] s2;
            bool compareAscii = false;
            if (_wildcardQuery) s2 = AdapterTranslate(query, AdapterIupacTable);
            else if (_wildcardRef) s2 = AdapterTranslate(query, AdapterAcgtTable);
            else { s2 = AdapterUpper(query); compareAscii = true; }

            int m = _m, n = query.Length;
            double maxErrorRate = _maxErrorRate;
            int k = (int)(maxErrorRate * m);
            int maxN = n, minN = 0;
            if (!_startInQuery)
                maxN = Math.Min(n, m + k);
            if (!_stopInQuery)
                minN = Math.Max(0, n - m - k);

            var cost = new int[m + 1];
            var score = new int[m + 1];
            var origin = new int[m + 1];
            int delCost = _indelCost, insCost = _indelCost;
            for (int i = 0; i <= m; i++)
            {
                if (!_startInRef && !_startInQuery)
                {
                    score[i] = LegacyScores ? 0 : i * DeletionScore; cost[i] = Math.Max(i, minN) * delCost; origin[i] = 0;
                }
                else if (_startInRef && !_startInQuery)
                {
                    score[i] = 0; cost[i] = minN * delCost; origin[i] = Math.Min(0, minN - i);
                }
                else if (!_startInRef && _startInQuery)
                {
                    score[i] = LegacyScores ? 0 : i * DeletionScore; cost[i] = i * delCost; origin[i] = Math.Max(0, minN - i);
                }
                else
                {
                    score[i] = 0; cost[i] = Math.Min(i, minN) * delCost; origin[i] = minN - i;
                }
            }

            int bestRefStop = m, bestQueryStop = n, bestCost = m + n + 1, bestOrigin = 0, bestScore = 0;
            int last = Math.Min(m, k + 1);
            if (_startInRef)
                last = m;
            int lastFilledI = 0;
            int originIncrement = _startInQuery ? 1 : 0;
            int insertionCostIncrement = _startInQuery ? 0 : insCost;
            int insertionScoreIncrement = _startInQuery ? 0 : InsertionScore;
            // `origin`/`cost`/`score` locals of the Cython function (the last-column search reads the stale `origin`)
            int cCost = 0, cScore = 0, cOrigin = 0;

            for (int j = minN + 1; j <= maxN; j++)
            {
                int dCost = cost[0], dScore = score[0], dOrigin = origin[0];
                origin[0] += originIncrement;
                cost[0] += insertionCostIncrement;
                if (!LegacyScores) score[0] += insertionScoreIncrement;
                for (int i = 1; i <= last; i++)
                {
                    bool equal = compareAscii ? _ref[i - 1] == s2[j - 1] : (_ref[i - 1] & s2[j - 1]) != 0;
                    if (equal)
                    {
                        cCost = dCost; cOrigin = dOrigin; cScore = dScore + MatchScore;
                    }
                    else
                    {
                        int curCost = cost[i], curScore = score[i], curOrigin = origin[i];
                        int prevCost = cost[i - 1], prevScore = score[i - 1], prevOrigin = origin[i - 1];
                        int costDiag = dCost + 1;
                        int costInsertion = curCost + insCost;
                        int costDeletion = prevCost + delCost;
                        if (costDiag <= costDeletion && costDiag <= costInsertion)
                        {
                            cCost = costDiag; cOrigin = dOrigin; cScore = dScore + MismatchScore;
                        }
                        else if (costDeletion <= costInsertion)
                        {
                            cCost = costDeletion; cOrigin = prevOrigin; cScore = prevScore + DeletionScore;
                        }
                        else
                        {
                            cCost = costInsertion; cOrigin = curOrigin; cScore = curScore + InsertionScore;
                        }
                    }

                    dCost = cost[i]; dScore = score[i]; dOrigin = origin[i];
                    cost[i] = cCost; origin[i] = cOrigin; score[i] = cScore;
                }

                lastFilledI = last;
                while (last >= 0 && cost[last] > k)
                    last--;
                if (last < m)
                    last++;
                else if (_stopInQuery)
                {
                    cCost = cost[m]; cScore = score[m]; cOrigin = origin[m];
                    int length = m + Math.Min(cOrigin, 0);
                    int curEffective = length;
                    if (_wildcardRef)
                        curEffective = length < m ? length - (_nCounts[m] - _nCounts[m - length]) : _effectiveLength;
                    bool acceptable = length >= _minOverlap && cCost <= curEffective * maxErrorRate;
                    int bestLength = m + Math.Min(bestOrigin, 0);
                    if (acceptable && (bestCost == m + n + 1
                        || (cOrigin <= bestOrigin + m / 2 && cScore > bestScore)
                        || (length > bestLength && cScore > bestScore)))
                    {
                        bestScore = cScore; bestCost = cCost; bestOrigin = cOrigin; bestRefStop = m; bestQueryStop = j;
                        if (cCost == 0 && cOrigin >= 0)
                            break;
                    }
                }
            }

            if (maxN == n)
            {
                int firstI = _stopInRef ? 0 : m;
                for (int i = lastFilledI; i >= firstI; i--)
                {
                    int length = i + Math.Min(origin[i], 0);
                    int c = cost[i], sc = score[i];
                    int curEffective;
                    if (_wildcardRef)
                    {
                        if (length < m)
                        {
                            int refStart = -Math.Min(origin[i], 0);
                            curEffective = length - (_nCounts[i] - _nCounts[refStart]);
                        }
                        else
                            curEffective = _effectiveLength;
                    }
                    else
                        curEffective = length;

                    bool acceptable = length >= _minOverlap && c <= curEffective * maxErrorRate;
                    int bestLength = bestRefStop + Math.Min(bestOrigin, 0);
                    // `cOrigin` is the stale Cython local `origin` (not origin[i]); reproduced as in the source
                    if (acceptable && (bestCost == m + n + 1
                        || (cOrigin <= bestOrigin + m / 2 && sc > bestScore)
                        || (length > bestLength && sc > bestScore)))
                    {
                        bestScore = sc; bestCost = c; bestOrigin = origin[i]; bestRefStop = i; bestQueryStop = n;
                    }
                }
            }

            if (bestCost == m + n + 1)
                return null;
            int refStartOut, queryStartOut;
            if (bestOrigin >= 0) { refStartOut = 0; queryStartOut = bestOrigin; }
            else { refStartOut = -bestOrigin; queryStartOut = 0; }
            return (refStartOut, bestRefStop, queryStartOut, bestQueryStop, bestScore, bestCost);
        }
    }
}
