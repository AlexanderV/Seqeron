// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Repeats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Emboss.Repeats;

/// <summary>One word match of the match table (<c>EmbPWordMatch</c> of <c>embword.h</c>): 0-based starts in the two sequences and the length; the minimal set shortens a match in place.</summary>
public interface IEmbossWordMatchSpan
{
    /// <summary>The start in the sequence of the word table (<c>seq1start</c>).</summary>
    int Start1 { get; set; }

    /// <summary>The start in the query sequence (<c>seq2start</c>).</summary>
    int Start2 { get; set; }

    /// <summary>The length of the match.</summary>
    int Length { get; set; }
}

/// <summary>One word match of <see cref="IEmbossWordMatchSpan"/>.</summary>
public sealed class EmbossWordMatch(int start1, int start2, int length) : IEmbossWordMatchSpan
{
    /// <inheritdoc />
    public int Start1 { get; set; } = start1;

    /// <inheritdoc />
    public int Start2 { get; set; } = start2;

    /// <inheritdoc />
    public int Length { get; set; } = length;
}

/// <summary>
/// <c>embWordMatchMin</c> and <c>wordDeadZone</c> of <c>nucleus/embword.c</c> (EMBOSS 6.6.0): the list of word matches reduced to the minimal set of the best non-overlapping matches. One implementation for the programs that use it
/// (<c>dotpath</c>, <c>diffseq</c>, <c>megamerger</c>; B09 WP110c moved it here from the megamerger port).
/// </summary>
public static class EmbossWordMatchMin
{
    /// <summary>
    /// <c>embWordBuildMatchTable</c> of a sequence against the word table of the other one (<paramref name="matcher"/>), ordered as <c>wordOrderMatchTable</c> does (longest first, then by the start in the first and in the second sequence);
    /// the caller has checked that the sequence is not shorter than the word (the library warns and returns an empty list).
    /// </summary>
    public static List<EmbossWordMatch> BuildMatchTable(EmbossRepeatPrograms.PairWordMatcher matcher, string query, bool order = true)
    {
        var list = matcher.Matches(query).Select(m => new EmbossWordMatch(m.PositionInText, m.PositionInQuery, m.Length)).ToList();
        if (order)
            list.Sort(Order);
        return list;
    }

    /// <summary><c>wordMatchCmp</c>: longest first, then by start in the first sequence, then in the second.</summary>
    public static int Order(IEmbossWordMatchSpan a, IEmbossWordMatchSpan b)
    {
        if (a.Length != b.Length)
            return a.Length < b.Length ? 1 : -1;
        if (a.Start1 != b.Start1)
            return a.Start1 > b.Start1 ? 1 : -1;
        if (a.Start2 != b.Start2)
            return a.Start2 > b.Start2 ? 1 : -1;
        return 0;
    }

    /// <summary>
    /// <c>embWordMatchMin</c>. The program keeps the not yet decided matches in a list sorted by wordMatchCmp, takes the first one into the minimal set, removes every match inside its dead zone, shortens the ones
    /// that overlap it and sorts the list again when a match was shortened. Same result here (and the same exceptions in the same order: every remaining match is examined against every taken one),
    /// without the O(k) shift of RemoveAt(0) / RemoveAt(i) and without sorting the whole list again (A4-6): the head is an index, one pass compacts the survivors in place, and the shortened matches
    /// (whose key changed) are sorted on their own and merged back into the sorted survivors.
    /// </summary>
    public static void MinimalMatchSet<T>(List<T> matchlist, int wordLength, CancellationToken cancellationToken = default)
        where T : class, IEmbossWordMatchSpan
    {
        var comparer = Comparer<T>.Create((a, b) => Order(a, b));
        matchlist.Sort(comparer);
        var minlist = new List<T>();
        var shortened = new List<T>();
        var merged = new List<T>();
        int head = 0;
        while (head < matchlist.Count)
        {
            AlignmentCancellation.Poll(cancellationToken);
            var thismatch = matchlist[head++];
            minlist.Add(thismatch);
            int deadx1 = thismatch.Start1, deady1 = thismatch.Start2;
            int deadx2 = thismatch.Start1 + thismatch.Length - 1, deady2 = thismatch.Start2 + thismatch.Length - 1;
            int write = head;
            shortened.Clear();
            for (int read = head; read < matchlist.Count; read++)
            {
                var m = matchlist[read];
                int result = DeadZone(m, deadx1, deady1, deadx2, deady2, wordLength);
                if (result == 1)
                    continue;
                if (result == 2)
                    shortened.Add(m);
                else
                    matchlist[write++] = m;
            }

            matchlist.RemoveRange(write, matchlist.Count - write);
            if (shortened.Count == 0)
                continue;

            // the shortened matches have new keys: sort them and merge them with the survivors (both runs are sorted by wordMatchCmp)
            shortened.Sort(comparer);
            merged.Clear();
            int a = head, b = 0;
            while (a < matchlist.Count && b < shortened.Count)
                merged.Add(Order(shortened[b], matchlist[a]) < 0 ? shortened[b++] : matchlist[a++]);
            while (a < matchlist.Count)
                merged.Add(matchlist[a++]);
            while (b < shortened.Count)
                merged.Add(shortened[b++]);
            matchlist.RemoveRange(head, matchlist.Count - head);
            matchlist.AddRange(merged);
        }

        matchlist.Clear();
        minlist.Sort((a, b) => a.Start1 != b.Start1 ? a.Start1.CompareTo(b.Start1) : a.Start2.CompareTo(b.Start2));
        matchlist.AddRange(minlist);
    }

    /// <summary><c>wordDeadZone</c>: 0 live, 1 dead (remove), 2 truncated.</summary>
    /// <exception cref="InvalidOperationException">A match on the diagonal of the match, or one that no case catches (<c>ajFatal</c> of the library).</exception>
    public static int DeadZone(IEmbossWordMatchSpan match, int deadx1, int deady1, int deadx2, int deady2, int minlength)
    {
        int startx = match.Start1, starty = match.Start2;
        int endx = match.Start1 + match.Length - 1, endy = match.Start2 + match.Length - 1;

        if (startx > deadx2 && starty > deady2)
            return 0;
        if (endx < deadx1 && endy < deady1)
            return 0;
        if (starty >= deady1 && endx <= deadx2)
            return 1;
        if (endy <= deady2 && startx >= deadx1)
            return 1;

        string where = $"startx={startx}, starty={starty}, endx={endx}, endy={endy}, deadx1={deadx1}, deady1={deady1}, deadx2={deadx2}, deady2={deady2}";
        if (endy < deady2)
        {
            if (startx - starty < deadx1 - deady1)
                match.Length = deady1 - starty;
            else if (startx - starty > deadx1 - deady1)
                match.Length = deadx1 - startx;
            else
                throw new InvalidOperationException("Found a match where match is on the same diagonal: " + where);
        }
        else if (starty > deady1)
        {
            if (startx - starty < deadx1 - deady1)
            {
                match.Length = endx - deadx2;
                match.Start1 = deadx2 + 1;
                match.Start2 += deadx2 - startx + 1;
            }
            else if (startx - starty > deadx1 - deady1)
            {
                match.Length = endy - deady2;
                match.Start1 += deady2 - starty + 1;
                match.Start2 = deady2 + 1;
            }
            else
            {
                throw new InvalidOperationException("Found a match where match is on the same diagonal: " + where);
            }
        }
        else
        {
            throw new InvalidOperationException("Found a match that was not caught by any case: " + where);
        }

        return match.Length < minlength ? 1 : 2;
    }
}
