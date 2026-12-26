// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Motifs, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Emboss.Motifs;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Emboss.Motifs;

using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Analysis.GenomicAnalyzer;

// B09 A2-32 / A2-35: the fuzznuc pattern language (FuzznucPattern) on a sequence, and the string overloads of the motif finders.
// The scan itself is the canonical ApproximateMatcher (Hamming, IUPAC pattern codes) run on every fixed-length expansion of the pattern.
public static partial class EmbossMotifPrograms
{
    #region Pattern hits (fuzznuc -pattern language)

    /// <summary>
    /// Every hit of an EMBOSS <c>fuzznuc</c> pattern (<see cref="FuzznucPattern"/>: IUPAC letters, <c>[ACG]</c> classes, <c>{AG}</c> exclusions, <c>N(3)</c> repeats,
    /// <c>A(2,4)</c> length ranges, <c>&lt;</c> / <c>&gt;</c> anchors) in a DNA sequence, on the forward strand and optionally on the reverse-complement strand
    /// (<c>fuzznuc -complement</c>), with at most <paramref name="maxMismatches"/> substituted positions per hit (<c>-pmismatch</c>).
    /// </summary>
    /// <remarks>
    /// <para>
    /// A hit is a window <c>S[p..p+L)</c>: some fixed-length expansion of the pattern (<see cref="FuzznucPattern.Expand"/>) of length L agrees with it at all but at most
    /// k positions (a base agrees when it is in the base set of the expansion's IUPAC letter; Hamming distance, substitutions only, no gaps). Like the binary, a range reports
    /// <b>every</b> window length that matches (<c>A(2,3)</c> on <c>AAAA</c> gives 2-mers at 0, 1, 2 and 3-mers at 0, 1), overlapping hits included; the same window reached through
    /// several expansions is one hit with the smallest mismatch count (the binary's <c>*mismatch</c> note). A reverse hit is a window that matches the
    /// <see cref="FuzznucPattern.ReverseComplement"/> of the pattern; its <see cref="PatternHit.Position"/> is the forward-strand start (fuzznuc / GFF convention) and the anchors swap
    /// (<c>&lt;ACG</c> on the reverse strand must end at the last base of the sequence). <c>&lt;</c> requires <c>Position = 0</c>, <c>&gt;</c> requires <c>Position + Length = n</c>.
    /// Hits are ordered by position, then length, forward before reverse.
    /// </para>
    /// <para>
    /// Two fuzznuc search classes are reproduced exactly (EMBOSS <c>embpat.c</c>, read and checked on the binary): with <paramref name="maxMismatches"/> &gt; 0 a pattern that has
    /// a range <c>X(n,m)</c> is searched by a recursive matcher (<c>patOUBrute</c>) that tolerates mismatches only in the mandatory part — the fixed elements and the first n
    /// repeats of each range; the extra repeats beyond n must match exactly (<see cref="FuzznucPattern.ExpandWithExtras"/>) — and that matcher fails when pattern elements are
    /// left over at the end of the scanned strand, so a hit whose last element is an empty optional element never ends on the last base; and an exact (k = 0) range pattern that
    /// starts with <c>&lt;</c> is searched by a regular expression that returns only the longest match at the anchor (on the reverse strand: only the longest
    /// window that ends at the last base). Fixed-length patterns, and every other combination, report all windows.
    /// </para>
    /// <para>
    /// The scan is the canonical <see cref="ApproximateMatcher"/> Hamming matcher over each expansion (O(n·m) per expansion, no index). Verified against EMBOSS fuzznuc 6.6.0 on
    /// 3 000+ random syntax-tree patterns (positions, ends, strands and mismatch notes), see docs/Evidence/GENOMIC-MOTIFS-001-Evidence.md.
    /// </para>
    /// </remarks>
    /// <param name="sequence">Subject sequence.</param>
    /// <param name="pattern">The pattern text.</param>
    /// <param name="maxMismatches">Maximum substitutions per hit (default 0 = exact).</param>
    /// <param name="bothStrands">Also search the reverse-complement strand.</param>
    /// <param name="cancellationToken">Cancellation token.</param>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> or <paramref name="pattern"/> is null.</exception>
    /// <exception cref="ArgumentException">The pattern is invalid (see <see cref="FuzznucPattern.Parse"/>).</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxMismatches"/> is negative.</exception>
    public static IReadOnlyList<PatternHit> FindPatternHits(
        DnaSequence sequence, string pattern, int maxMismatches = 0, bool bothStrands = false, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return FindPatternHits(sequence, FuzznucPattern.Parse(pattern), maxMismatches, bothStrands, cancellationToken);
    }

    /// <summary>
    /// <see cref="FindPatternHits(DnaSequence, string, int, bool, CancellationToken)"/> with an already parsed pattern.
    /// </summary>
    /// <param name="sequence">Subject sequence.</param>
    /// <param name="pattern">The parsed pattern.</param>
    /// <param name="maxMismatches">Maximum substitutions per hit.</param>
    /// <param name="bothStrands">Also search the reverse-complement strand.</param>
    /// <param name="cancellationToken">Cancellation token.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxMismatches"/> is negative.</exception>
    public static IReadOnlyList<PatternHit> FindPatternHits(
        DnaSequence sequence, FuzznucPattern pattern, int maxMismatches = 0, bool bothStrands = false, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return SequenceTextHits(sequence.Sequence, pattern, maxMismatches, bothStrands, true, cancellationToken);
    }

    /// <summary>
    /// <see cref="FindPatternHits(DnaSequence, string, int, bool, CancellationToken)"/> on a nucleotide <b>string</b> (N runs, IUPAC codes, lower case). The search is the engine of <c>embpat.c</c> that the
    /// command line of <c>fuzznuc</c> uses (B09 WP112r2c, F470; <see cref="FuzznucPattern"/> only validates the pattern text): the sequence is read exactly as the program reads it (A3-12a, 1 350 oracle rows; U reads as T),
    /// a pattern IUPAC letter matches every sequence symbol whose base set lies within the letter's (pattern <c>R</c> matches A, G and R; sequence <c>R</c> matches pattern R, V, D and N but not A, M or Y), <c>N</c> matches every symbol,
    /// a class <c>[ACG]</c> matches its plain bases only, an exclusion <c>{AG}</c> matches every symbol not listed, and the reverse strand is the IUPAC reverse complement of the sequence searched with the same pattern.
    /// A number of mismatches not below the real length of a pattern searched by the Tarhio-Ukkonen/Bleasby method is refused as the program refuses it (<c>embPatCompileII</c>), by an <see cref="ArgumentException"/>.
    /// <paramref name="sequenceAmbiguity"/> is kept for compatibility and has no effect: the program reads the codes always (the earlier literal reading, in which a symbol other than A/C/G/T matched nothing, differed from the program).
    /// </summary>
    /// <param name="sequence">Subject nucleotide string.</param>
    /// <param name="pattern">The pattern text.</param>
    /// <param name="maxMismatches">Maximum substitutions per hit.</param>
    /// <param name="bothStrands">Also search the reverse-complement strand.</param>
    /// <param name="cancellationToken">Cancellation token.</param>
    /// <param name="sequenceAmbiguity">No effect (kept for compatibility): the sequence is read as fuzznuc reads it.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The pattern is invalid, or <paramref name="maxMismatches"/> is not below the real pattern length.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxMismatches"/> is negative.</exception>
    public static IReadOnlyList<PatternHit> FindPatternHits(
        string sequence, string pattern, int maxMismatches = 0, bool bothStrands = false, CancellationToken cancellationToken = default, bool sequenceAmbiguity = false)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return FindPatternHits(sequence, FuzznucPattern.Parse(pattern), maxMismatches, bothStrands, cancellationToken, sequenceAmbiguity);
    }

    /// <summary>
    /// <see cref="FindPatternHits(string, string, int, bool, CancellationToken, bool)"/> for a sequence read with the qualifiers <c>-sbegin -send -sreverse -slower -supper -snucleotide -sprotein</c> (A5-7; ACD type <c>dna</c>, IUPAC letters of the sequence
    /// read as fuzznuc reads them). The search is on the sequence as used (the range, reverse-complemented for <c>-sreverse</c>) and the hits are reported on the ORIGINAL strand, as the program's feature table is reversed with the sequence:
    /// <see cref="PatternHit.Position"/> is the 0-based forward-strand start in the original sequence and <see cref="PatternHit.IsReverseStrand"/> is flipped for a reversed sequence (a pattern found on the reverse complement of the original is a hit on its minus strand).
    /// </summary>
    /// <param name="sequence">The nucleotide sequence.</param>
    /// <param name="qualifiers">The sequence qualifiers; null = none.</param>
    /// <param name="pattern">The pattern text.</param>
    /// <param name="maxMismatches">Maximum substitutions per hit (<c>-pmismatch</c>).</param>
    /// <param name="bothStrands">Also search the reverse-complement strand (<c>-complement</c>).</param>
    /// <param name="cancellationToken">Cancellation token.</param>
    /// <param name="programOrder">A range pattern with mismatches: return the hits in the order of the program's list, a window once per matching unrolling (F195), instead of one hit per window sorted by position (the report programs use it).</param>
    /// <exception cref="ArgumentException">The sequence is empty after reading, or <c>-sprotein</c> is given (fuzznuc needs a nucleotide sequence), or the pattern is invalid.</exception>
    public static IReadOnlyList<PatternHit> FindPatternHits(
        string sequence, EmbossSequenceQualifiers? qualifiers, string pattern, int maxMismatches = 0, bool bothStrands = false, CancellationToken cancellationToken = default, bool programOrder = false)
    {
        ArgumentNullException.ThrowIfNull(pattern);
        return FindPatternHits(sequence, qualifiers, FuzznucPattern.Parse(pattern), maxMismatches, bothStrands, cancellationToken, programOrder);
    }

    /// <summary><see cref="FindPatternHits(string, EmbossSequenceQualifiers?, string, int, bool, CancellationToken)"/> with an already parsed pattern.</summary>
    public static IReadOnlyList<PatternHit> FindPatternHits(
        string sequence, EmbossSequenceQualifiers? qualifiers, FuzznucPattern pattern, int maxMismatches = 0, bool bothStrands = false, CancellationToken cancellationToken = default, bool programOrder = false)
    {
        var view = EmbossInputSequence.Read(sequence, qualifiers, EmbossSequenceType.Dna);
        var hits = FindPatternHits(view.Residues, pattern, maxMismatches, bothStrands, cancellationToken, sequenceAmbiguity: true, programOrder: programOrder);
        var mapped = new List<PatternHit>(hits.Count);
        foreach (var h in hits)
        {
            var (start, _) = view.ReportedRange(h.Position, h.Length);
            mapped.Add(h with { Position = start - 1, IsReverseStrand = view.Reversed ? !h.IsReverseStrand : h.IsReverseStrand });
        }

        return mapped;
    }

    /// <summary><see cref="FindPatternHits(string, string, int, bool, CancellationToken, bool)"/> with an already parsed pattern.</summary>
    /// <param name="sequence">Subject nucleotide string.</param>
    /// <param name="pattern">The parsed pattern.</param>
    /// <param name="maxMismatches">Maximum substitutions per hit.</param>
    /// <param name="bothStrands">Also search the reverse-complement strand.</param>
    /// <param name="cancellationToken">Cancellation token.</param>
    /// <param name="sequenceAmbiguity">No effect (kept for compatibility): the sequence is read as fuzznuc reads it.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxMismatches"/> is negative.</exception>
    public static IReadOnlyList<PatternHit> FindPatternHits(
        string sequence, FuzznucPattern pattern, int maxMismatches = 0, bool bothStrands = false, CancellationToken cancellationToken = default, bool sequenceAmbiguity = false, bool programOrder = false)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return SequenceTextHits(sequence, pattern, maxMismatches, bothStrands, sequenceAmbiguity, cancellationToken, programOrder);
    }

    /// <summary>
    /// Several named patterns at once (<c>fuzznuc -pattern @file</c>; see <see cref="FuzznucPattern.ParsePatternFile"/>): the hits of each pattern, keyed by its name, in the order
    /// of <paramref name="patterns"/>; a pattern without a hit is present with an empty list. <paramref name="maxMismatches"/> applies to every pattern (<c>-pmismatch</c>).
    /// </summary>
    /// <param name="sequence">Subject sequence.</param>
    /// <param name="patterns">The named patterns; names must be distinct.</param>
    /// <param name="maxMismatches">Maximum substitutions per hit.</param>
    /// <param name="bothStrands">Also search the reverse-complement strand.</param>
    /// <param name="cancellationToken">Cancellation token.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Two patterns have the same name.</exception>
    public static IReadOnlyDictionary<string, IReadOnlyList<PatternHit>> FindPatternHits(
        DnaSequence sequence, IEnumerable<NamedPattern> patterns, int maxMismatches = 0, bool bothStrands = false, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentNullException.ThrowIfNull(patterns);
        return NamedPatternHits(sequence.Sequence, patterns, maxMismatches, bothStrands, false, cancellationToken);
    }

    /// <summary><see cref="FindPatternHits(DnaSequence, IEnumerable{NamedPattern}, int, bool, CancellationToken)"/> on a nucleotide string.</summary>
    /// <param name="sequence">Subject nucleotide string.</param>
    /// <param name="patterns">The named patterns.</param>
    /// <param name="maxMismatches">Maximum substitutions per hit.</param>
    /// <param name="bothStrands">Also search the reverse-complement strand.</param>
    /// <param name="cancellationToken">Cancellation token.</param>
    /// <param name="sequenceAmbiguity">No effect (kept for compatibility): the sequence is read as fuzznuc reads it.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Two patterns have the same name.</exception>
    public static IReadOnlyDictionary<string, IReadOnlyList<PatternHit>> FindPatternHits(
        string sequence, IEnumerable<NamedPattern> patterns, int maxMismatches = 0, bool bothStrands = false, CancellationToken cancellationToken = default, bool sequenceAmbiguity = false)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentNullException.ThrowIfNull(patterns);
        return NamedPatternHits(sequence, patterns, maxMismatches, bothStrands, sequenceAmbiguity, cancellationToken);
    }

    // the fuzznuc reader drops the gap characters and every other non-letter but * (A4-3); U is read as T; the search is the engine of embpat.c (F470)
    private static List<PatternHit> SequenceTextHits(string sequence, FuzznucPattern pattern, int maxMismatches, bool bothStrands, bool sequenceAmbiguity, CancellationToken cancellationToken, bool programOrder = false)
    {
        ArgumentNullException.ThrowIfNull(pattern);
        _ = sequenceAmbiguity;
        string upper = EmbossSequenceReader.Clean(sequence).ToUpperInvariant().Replace('U', 'T');
        return NucleotideHits(upper, pattern, maxMismatches, bothStrands, programOrder, cancellationToken);
    }

    private static Dictionary<string, IReadOnlyList<PatternHit>> NamedPatternHits(
        string text, IEnumerable<NamedPattern> patterns, int maxMismatches, bool bothStrands, bool sequenceAmbiguity, CancellationToken cancellationToken)
    {
        var result = new Dictionary<string, IReadOnlyList<PatternHit>>(StringComparer.Ordinal);
        foreach (var named in patterns)
        {
            string name = named.Name;
            if (result.ContainsKey(name))
                throw new ArgumentException($"Two patterns are named '{name}'.", nameof(patterns));
            // a pattern read from a pattern file carries its own mismatches (<mismatch=n> of its header, else -pmismatch)
            result[name] = SequenceTextHits(text, named.Pattern, named.Mismatch ?? maxMismatches, bothStrands, sequenceAmbiguity, cancellationToken);
        }

        return result;
    }

    #endregion

    #region String overloads of the motif finders (A2-35)

    /// <summary>
    /// <see cref="FindMotif(DnaSequence, string)"/> on a nucleotide <b>string</b> (N runs, IUPAC codes, lower case). Case-insensitive; a symbol other than A/C/G/T in the
    /// sequence matches nothing, so no window containing one is an occurrence (and a motif that contains one has none, as on a <see cref="DnaSequence"/>). For an A/C/G/T string
    /// the result equals the <see cref="DnaSequence"/> overload.
    /// </summary>
    /// <param name="sequence">Subject nucleotide string. Must not be <c>null</c>.</param>
    /// <param name="motif">Exact motif; a null or empty motif yields an empty list.</param>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is <c>null</c>.</exception>
    public static IReadOnlyList<int> FindMotif(string sequence, string motif)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        if (string.IsNullOrEmpty(motif))
            return Array.Empty<int>();
        return KmerAnalyzer.FindKmerPositions(QueryText(sequence.ToUpperInvariant()), motif).ToList();
    }

    /// <summary>
    /// <see cref="FindKnownMotifs(DnaSequence, IEnumerable{string})"/> on a nucleotide <b>string</b>; the rule of <see cref="FindMotif(string, string)"/> (non-A/C/G/T never match).
    /// Many-motif sets use one linear scan per motif (the suffix-tree route needs a <see cref="DnaSequence"/>).
    /// </summary>
    /// <param name="sequence">Subject nucleotide string. Must not be <c>null</c>.</param>
    /// <param name="motifs">Motifs to search.</param>
    /// <exception cref="ArgumentNullException">An argument is <c>null</c>.</exception>
    public static Dictionary<string, IReadOnlyList<int>> FindKnownMotifs(string sequence, IEnumerable<string> motifs)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentNullException.ThrowIfNull(motifs);
        var found = SearchKnownMotifs(QueryText(sequence.ToUpperInvariant()), null, motifs, bothStrands: false, allowIupac: false);
        var result = new Dictionary<string, IReadOnlyList<int>>(found.Count);
        foreach (var (key, (forward, _)) in found)
            result[key] = forward;
        return result;
    }

    /// <summary>
    /// <see cref="FindKnownMotifHits(DnaSequence, IEnumerable{string}, bool, bool, int, CancellationToken)"/> on a nucleotide <b>string</b>: strands, IUPAC motifs and the mismatch budget
    /// work as there, but a sequence symbol other than A/C/G/T matches no motif symbol (not even <c>N</c> with <paramref name="allowIupac"/>) and costs a mismatch when
    /// <paramref name="maxMismatches"/> &gt; 0 — the sequence side is literal, as in the canonical motif finders.
    /// </summary>
    /// <param name="sequence">Subject nucleotide string. Must not be <c>null</c>.</param>
    /// <param name="motifs">Motifs to search.</param>
    /// <param name="bothStrands">Also report occurrences on the reverse strand.</param>
    /// <param name="allowIupac">Interpret IUPAC ambiguity codes in the motifs.</param>
    /// <param name="maxMismatches">Maximum number of mismatching positions per hit.</param>
    /// <param name="cancellationToken">Cancellation token.</param>
    /// <exception cref="ArgumentNullException">An argument is <c>null</c>.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxMismatches"/> is negative.</exception>
    public static Dictionary<string, IReadOnlyList<KnownMotifHit>> FindKnownMotifHits(
        string sequence,
        IEnumerable<string> motifs,
        bool bothStrands = false,
        bool allowIupac = false,
        int maxMismatches = 0,
        CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentNullException.ThrowIfNull(motifs);
        ArgumentOutOfRangeException.ThrowIfNegative(maxMismatches);
        AlignmentCancellation.Poll(cancellationToken);

        string text = QueryText(sequence.ToUpperInvariant());
        if (maxMismatches > 0)
            return FindKnownMotifHitsApproximate(text, motifs, bothStrands, allowIupac, maxMismatches, cancellationToken);

        var found = SearchKnownMotifs(text, null, motifs, bothStrands, allowIupac, cancellationToken);
        var result = new Dictionary<string, IReadOnlyList<KnownMotifHit>>(found.Count);
        foreach (var (key, (forward, reverse)) in found)
            result[key] = MergeStrandHits(forward, reverse);
        return result;
    }

    #endregion
}

/// <summary>
/// A hit of <see cref="EmbossMotifPrograms.FindPatternHits(DnaSequence, string, int, bool, CancellationToken)"/>: the 0-based forward-strand start and the length of the matching window,
/// the strand it matched on and its Hamming distance to the pattern (fuzznuc's <c>*mismatch</c> note, 0 for an exact hit).
/// </summary>
/// <param name="Position">0-based start of the window on the forward strand.</param>
/// <param name="Length">Window length (a range such as <c>A(2,4)</c> yields hits of several lengths).</param>
/// <param name="IsReverseStrand">The window matches the reverse complement of the pattern.</param>
/// <param name="Mismatches">Substituted positions, ≤ the allowed maximum.</param>
public readonly record struct PatternHit(int Position, int Length, bool IsReverseStrand, int Mismatches = 0)
{
    /// <summary>Exclusive end of the window (0-based).</summary>
    public int End => Position + Length;
}
