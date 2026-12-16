// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Motifs, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
namespace Seqeron.Genomics.Emboss.Motifs;

using Seqeron.Genomics.Analysis;

public static partial class EmbossMotifPrograms
{
    // B09 WP112r2c (R15-12r2c, F470): the ONE search of the pattern programs. The library API (FindPatternHits, FindProteinPatternHits, FindTranslatedPatternHits and through them the MCP tools find_pattern_hits, fuzzpro, fuzztran)
    // searches with the engine of embpat.c that the command lines of fuzznuc / fuzzpro / fuzztran use (EmbossPat.GetTypeII / CompileII / SearchAllII); FuzznucPattern / ProteinPattern are the validation of the argument only.

    /// <summary>A hit of the engine in the text it searched: the 1-based first and last position, the length and the mismatches (<c>*mismatch</c>).</summary>
    private readonly record struct EngineHit(int Start, int End, int Length, int Mismatches);

    // embPatGetTypeII + embPatCompileII of the pattern, as the pattern list of the programs does it (the refusals of embPatClassify and the fatal of embPatCompileII are exceptions here)
    private static EmbossPat.FuzzCompiled CompileEnginePattern(string pattern, int maxMismatches, bool protein)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(maxMismatches);
        uint mismatch = (uint)maxMismatches;
        var warnings = new List<string>();
        var compiled = EmbossPat.GetTypeII(EmbossStrOps.Upper(pattern), mismatch, protein, warnings.Add)
            ?? throw new ArgumentException($"The pattern '{pattern}' is refused by the pattern classification of EMBOSS: {string.Join(" ", warnings)}", nameof(pattern));
        try
        {
            EmbossPat.CompileII(compiled, mismatch);
        }
        catch (EmbossProgramFatalException)
        {
            throw new ArgumentException($"embPatCompileII: Mismatches ({mismatch}) must be less than the real pattern length ({compiled.M})", nameof(maxMismatches));
        }

        return compiled;
    }

    // embPatFuzzSearchAllII on a text that starts at position 1: the hits in the order the program pops them (a reverse search is made on the reverse complement of the sequence and its hits are mapped back to the forward strand)
    private static List<EngineHit> EngineSearch(EmbossPat.FuzzCompiled compiled, string text, int mismatch, bool reverse, CancellationToken cancellationToken)
    {
        using var scope = AlignmentCancellation.Enter(cancellationToken);
        AlignmentCancellation.Poll(cancellationToken);
        var hits = new List<EngineHit>();
        foreach (var m in EmbossPat.SearchAllII(compiled, text, 1u, (uint)mismatch, reverse))
        {
            int start = unchecked((int)m.Start), len = unchecked((int)m.Len);
            hits.Add(reverse ? new EngineHit(unchecked(text.Length - start - len + 2), unchecked(text.Length - start + 1), len, m.Mm) : new EngineHit(start, unchecked(start + len - 1), len, m.Mm));
        }

        AlignmentCancellation.Poll(cancellationToken);
        return hits;
    }

    // the hits of a nucleotide pattern in an upper-case text (U already T): the forward search, then the search of the reverse complement; programOrder = the order of the program's list, else one hit per window
    // (the smallest mismatch count) ordered by position, length, forward before reverse
    private static List<PatternHit> NucleotideHits(string upper, FuzznucPattern pattern, int maxMismatches, bool bothStrands, bool programOrder, CancellationToken cancellationToken)
    {
        var compiled = CompileEnginePattern(pattern.Source, maxMismatches, false);
        var all = new List<PatternHit>();
        if (upper.Length == 0)
            return all;                           // embPatternSeqSearchAll: no sequence, no search
        foreach (var h in EngineSearch(compiled, upper, maxMismatches, false, cancellationToken))
            all.Add(new PatternHit(h.Start - 1, h.Length, false, h.Mismatches));
        if (bothStrands)
            foreach (var h in EngineSearch(compiled, EmbossNuc.ReverseComplement(upper), maxMismatches, true, cancellationToken))
                all.Add(new PatternHit(h.Start - 1, h.Length, true, h.Mismatches));
        // the order of the program's list is returned for the search of a range pattern with mismatches (one hit for every unrolling that matches a window); every other search is one hit per window in position order
        if (programOrder && maxMismatches > 0 && pattern.Elements.Any(e => e.IsRange))
            return all;
        var best = new Dictionary<(int Position, int Length, bool Reverse), int>();
        foreach (var h in all)
        {
            var key = (h.Position, h.Length, h.IsReverseStrand);
            if (!best.TryGetValue(key, out int known) || h.Mismatches < known)
                best[key] = h.Mismatches;
        }

        return [.. best.OrderBy(kv => kv.Key.Position).ThenBy(kv => kv.Key.Length).ThenBy(kv => kv.Key.Reverse).Select(kv => new PatternHit(kv.Key.Position, kv.Key.Length, kv.Key.Reverse, kv.Value))];
    }
}
