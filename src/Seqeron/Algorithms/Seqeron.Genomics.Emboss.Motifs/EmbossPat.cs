// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (the restriction enzyme search of the library nucleus/embpat.c, used by application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Motifs, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2325, S1643
using System.Text;

namespace Seqeron.Genomics.Emboss.Motifs;

using Seqeron.Genomics.Analysis;

/// <summary>
/// The pattern library of EMBOSS 6.6.0 (nucleus/embpat.c): the restriction enzyme search of EMBOSS 6.6.0 (<c>embPatRestrictMatch</c>, <c>embPatRestrictScan</c>, <c>embPatRestrictRestrict</c>, <c>embPatRestrictPreferred</c> of <c>nucleus/embpat.c</c>): the enzymes of the file REBASE/embossre.enz
/// found in a sequence, the sites of the reverse strand, the cuts, the filter by the number of cuts, the removal of the isoschizomers; with <c>methylation</c> the sites of the data file Emethylsites.dat are masked first
/// (<c>patRestrictMethylMod</c>, which searches them with the pattern classes of <c>embPatGetType</c>: Boyer-Moore-Horspool, shift-or, shift-or with classes, regular expression). The lists of the library are stacks
/// (<c>ajListPush</c> puts at the front, <c>ajListPop</c> takes from the front) sorted by a stable <c>qsort</c> (B09 WP112, F442).
/// </summary>
public static partial class EmbossPat
{
    // ajlist: Push at the front, PushAppend at the back, Pop from the front; Sort = qsort (merge sort: stable)
    internal sealed class AjList<T> where T : class
    {
        public readonly List<T> Items = [];

        public int Count => Items.Count;

        public void Push(T item) => Items.Insert(0, item);

        public void PushAppend(T item) => Items.Add(item);

        public void Reverse() => Items.Reverse();

        public T? Pop()
        {
            if (Items.Count == 0)
                return null;
            var item = Items[0];
            Items.RemoveAt(0);
            return item;
        }

        public void Sort(Comparison<T> compare)
        {
            if (Items.Count <= 1)
                return;
            var sorted = Items.OrderBy(x => x, Comparer<T>.Create(compare)).ToList();
            Items.Clear();
            Items.AddRange(sorted);
        }
    }

    /// <summary>The restriction enzymes list the search result is collected in (<c>AjPList</c> of <c>EmbPMatMatch</c>): the first item is the front.</summary>
    public sealed class MatchList
    {
        internal readonly AjList<EmbossRestrictMatch> Inner = new();

        /// <summary>The matches from the front of the list.</summary>
        public IReadOnlyList<EmbossRestrictMatch> Items => Inner.Items;
    }

    // EmbOPatRestrict: one line of embossre.enz
    private sealed class Enzyme
    {
        public string Cod = "", Pat = "";
        public int[] Bin = [];
        public uint Len, Ncuts;
        public int Blunt, Cut1, Cut2, Cut3, Cut4;
    }

    // ---------------------------------------------------------------------------------------------------------------- the lines of a file

    // ajReadlineTrim: the lines without the line end (a CR before the LF too)
    internal static List<string> Lines(string text)
    {
        var lines = new List<string>();
        int pos = 0;
        while (pos < text.Length)
        {
            int nl = text.IndexOf('\n', pos);
            string line = nl < 0 ? text[pos..] : text[pos..nl];
            pos = nl < 0 ? text.Length : nl + 1;
            if (line.EndsWith('\r'))
                line = line[..^1];
            lines.Add(line);
        }

        return lines;
    }

    // ajSysFuncStrtok(p, "\t \n"): the tokens
    private static List<string> Tokens(string line)
    {
        var tokens = new List<string>();
        int i = 0;
        while (i < line.Length)
        {
            while (i < line.Length && line[i] is '\t' or ' ' or '\n')
                i++;
            if (i >= line.Length)
                break;
            int start = i;
            while (i < line.Length && line[i] is not ('\t' or ' ' or '\n'))
                i++;
            tokens.Add(line[start..i]);
        }

        return tokens;
    }

    // sscanf(p, "%u" / "%d"): the number at the start of the token (glibc: strtoul, the value cut to 32 bits); false when there is none
    private static bool ScanInt(string token, out uint value)
    {
        value = 0;
        int i = 0;
        while (i < token.Length && char.IsWhiteSpace(token[i]))
            i++;
        bool negative = false;
        if (i < token.Length && token[i] is '+' or '-')
            negative = token[i++] == '-';
        int start = i;
        UInt128 v = 0;
        while (i < token.Length && char.IsAsciiDigit(token[i]))
        {
            v = v * 10 + (uint)(token[i++] - '0');
            if (v > ulong.MaxValue)
                v = ulong.MaxValue;
        }

        if (i == start)
            return false;
        ulong l = (ulong)v;
        if (negative)
            l = unchecked(0UL - l);
        value = unchecked((uint)l);
        return true;
    }

    // embPatRestrictReadEntry: the next entry of the file (false: none, or a line that is not an entry)
    private static bool ReadEntry(Enzyme re, List<string> lines, ref int next)
    {
        string? line = null;
        while (next < lines.Count)
        {
            line = lines[next++];
            if (!(line.Length == 0 || line[0] is '#' or '!'))
                break;
            line = null;
        }

        if (line is null)
            return false;
        var t = Tokens(line);
        if (t.Count < 9)
        {
            // the fields up to the first one that is missing are read; the entry is refused
            return false;
        }

        re.Cod = t[0];
        re.Pat = t[1];
        var bin = t[1];
        if (!ScanInt(t[2], out uint len) || !ScanInt(t[3], out uint ncuts) || !ScanInt(t[4], out uint blunt) || !ScanInt(t[5], out uint c1)
            || !ScanInt(t[6], out uint c2) || !ScanInt(t[7], out uint c3) || !ScanInt(t[8], out uint c4))
            return false;
        re.Len = len;
        re.Ncuts = ncuts;
        re.Blunt = unchecked((int)blunt);
        re.Cut1 = unchecked((int)c1);
        re.Cut2 = unchecked((int)c2);
        re.Cut3 = unchecked((int)c3);
        re.Cut4 = unchecked((int)c4);
        if (len > bin.Length)
            throw new InvalidOperationException("embPatRestrictReadEntry converts len characters of the pattern to bits although the pattern is shorter: it writes beyond the string (heap overflow): the reference program has no defined result.");
        re.Bin = new int[bin.Length];
        for (int i = 0; i < len; i++)
            re.Bin[i] = EmbossNuc.AlphaToBin(bin[i]);
        for (int i = (int)len; i < bin.Length; i++)
            re.Bin[i] = bin[i];
        return true;
    }

    // ---------------------------------------------------------------------------------------------------------------- the hits

    // patRestrictPushHit
    private static void PushHit(Enzyme enz, AjList<EmbossRestrictMatch> l, uint pos, uint begin, uint len, bool forward)
    {
        var hit = new EmbossRestrictMatch { Cod = enz.Cod, Pat = enz.Pat, Len = enz.Len };
        int ilen = unchecked((int)(len + begin - 1));
        if (forward)
        {
            hit.Forward = true;
            hit.Start = unchecked(pos + begin);
            hit.Cut1 = unchecked((int)(pos + begin) + enz.Cut1 - 1);
            hit.Cut2 = unchecked((int)(pos + begin) + enz.Cut2 - 1);
            if (hit.Cut1 > ilen)
                hit.Cut1 = unchecked(hit.Cut1 - (int)len);
            if (hit.Cut2 > ilen)
                hit.Cut2 = unchecked(hit.Cut2 - (int)len);
            if (enz.Cut1 < 1)
                ++hit.Cut1;
            if (enz.Cut2 < 1)
                ++hit.Cut2;
            if (hit.Cut1 < 1)
            {
                hit.Cut1 = unchecked(hit.Cut1 + (int)len);
                hit.Circ12 = true;
            }

            if (hit.Cut2 < 1)
            {
                hit.Cut2 = unchecked(hit.Cut2 + (int)len);
                hit.Circ12 = true;
            }

            if (enz.Ncuts == 4)
            {
                hit.Cut3 = unchecked((int)(pos + begin) + enz.Cut3 - 1);
                hit.Cut4 = unchecked((int)(pos + begin) + enz.Cut4 - 1);
                if (hit.Cut3 > ilen)
                {
                    hit.Cut3 = unchecked(hit.Cut3 - (int)len);
                    hit.Circ34 = true;
                }

                if (hit.Cut4 > ilen)
                {
                    hit.Cut4 = unchecked(hit.Cut4 - (int)len);
                    hit.Circ34 = true;
                }
            }
            else
            {
                hit.Cut3 = hit.Cut4 = 0;
            }
        }
        else
        {
            hit.Forward = false;
            hit.Start = unchecked(len + begin - pos - 1);
            int baseValue = unchecked((int)(len + begin - pos));
            hit.Cut1 = unchecked(baseValue - enz.Cut1 - 1);
            hit.Cut2 = unchecked(baseValue - enz.Cut2 - 1);
            if (enz.Cut1 < 1)
                --hit.Cut1;
            if (enz.Cut2 < 1)
                --hit.Cut2;
            if (hit.Cut1 < 1)
            {
                hit.Cut1 = unchecked(hit.Cut1 + (int)len);
                hit.Circ12 = true;
            }

            if (hit.Cut2 < 1)
            {
                hit.Cut2 = unchecked(hit.Cut2 + (int)len);
                hit.Circ12 = true;
            }

            if (hit.Cut1 > ilen)
            {
                hit.Cut1 = unchecked(hit.Cut1 - (int)len);
                hit.Circ12 = true;
            }

            if (hit.Cut2 > ilen)
            {
                hit.Cut2 = unchecked(hit.Cut2 - (int)len);
                hit.Circ12 = true;
            }

            if (enz.Ncuts == 4)
            {
                hit.Cut3 = unchecked(baseValue - enz.Cut3 - 1);
                hit.Cut4 = unchecked(baseValue - enz.Cut4 - 1);
                if (hit.Cut3 < 0)
                {
                    hit.Cut3 = unchecked(hit.Cut3 + (int)len);
                    hit.Circ34 = true;
                }

                if (hit.Cut4 < 0)
                {
                    hit.Cut4 = unchecked(hit.Cut4 + (int)len);
                    hit.Circ34 = true;
                }
            }
            else
            {
                hit.Cut3 = hit.Cut4 = 0;
            }

            (hit.Cut1, hit.Cut2) = (hit.Cut2, hit.Cut1);
            (hit.Cut3, hit.Cut4) = (hit.Cut4, hit.Cut3);
        }

        l.Push(hit);
    }

    // embPatRestrictStartCompare, embPatRestrictCutCompare, embPatRestrictNameCompare
    private static int StartCompare(EmbossRestrictMatch a, EmbossRestrictMatch b)
    {
        uint astart = a.Start, bstart = b.Start;
        if (!a.Forward)
            astart = a.End;
        if (!b.Forward)
            bstart = b.End;
        return unchecked((int)(astart - bstart));
    }

    private static int CutCompare(EmbossRestrictMatch a, EmbossRestrictMatch b) => unchecked(a.Cut1 - b.Cut1);

    private static int NameCompare(EmbossRestrictMatch a, EmbossRestrictMatch b) => string.CompareOrdinal(a.Cod, b.Cod) switch { < 0 => -1, > 0 => 1, _ => 0 };

    // embPatRestrictScan
    private static uint Scan(Enzyme enz, string substr, int[] binstr, string revstr, int[] binrev, uint len, bool ambiguity, bool plasmid, uint min, uint max, uint begin, AjList<EmbossRestrictMatch> l)
    {
        if (len < enz.Len)
            return 0;
        uint limit = plasmid ? len : len - enz.Len + 1;
        int mincut = Math.Min(enz.Cut1, enz.Cut2);
        if (enz.Ncuts == 4)
            mincut = Math.Min(mincut, enz.Cut3);
        if (enz.Ncuts == 4)
            mincut = Math.Min(mincut, enz.Cut4);
        var tx = new AjList<EmbossRestrictMatch>();
        var ty = new AjList<EmbossRestrictMatch>();
        uint hits = 0;
        void ScanStrand(Func<int, int, bool> mismatchAt, bool forward)
        {
            for (uint i = 0; i < limit; ++i)
            {
                uint j;
                for (j = 0; j < enz.Len; ++j)
                {
                    if (mismatchAt((int)(i + j), (int)j))
                        break;
                }

                if (j == enz.Len && !plasmid && (unchecked(i + (uint)enz.Cut1) >= len || unchecked(i + (uint)enz.Cut2) >= len))
                    continue;
                if (j == enz.Len && (plasmid || unchecked(i + (uint)mincut + 1) > 0) && i < limit)
                {
                    ++hits;
                    PushHit(enz, tx, i, begin, len, forward);
                }
            }
        }

        if (ambiguity)
        {
            ScanStrand((k, j) => (enz.Bin[j] & binstr[k]) == 0 || binstr[k] == 15, true);
            ScanStrand((k, j) => (enz.Bin[j] & binrev[k]) == 0 || binrev[k] == 15, false);
        }
        else
        {
            ScanStrand((k, j) => enz.Pat[j] != substr[k] || substr[k] == 'N', true);
            ScanStrand((k, j) => enz.Pat[j] != revstr[k] || revstr[k] == 'N', false);
        }

        if (hits != 0)
        {
            tx.Sort(CutCompare);
            uint rhits = 0;
            int v = 0;
            for (uint i = 0; i < hits; ++i)
            {
                var m = tx.Pop()!;
                if (m.Cut1 != v)
                {
                    ty.Push(m);
                    ++rhits;
                    v = m.Cut1;
                }
                else if (i != 0 && m.Forward)
                {
                    var z = ty.Pop()!;
                    ty.Push(m);
                    _ = z;
                }
            }

            if (rhits < min || rhits > max)
                return 0;
            EmbossRestrictMatch? x;
            while ((x = ty.Pop()) is not null)
                l.Push(x);
            hits = rhits;
        }

        return hits;
    }

    // ---------------------------------------------------------------------------------------------------------------- Restrict, Preferred

    /// <summary><c>embPatRestrictPreferred</c>: the names of the enzymes replaced by the prototypes of the table (the file REBASE/embossre.equ).</summary>
    public static void Preferred(MatchList list, IReadOnlyDictionary<string, string> table)
    {
        foreach (var m in list.Inner.Items)
        {
            if (table.TryGetValue(m.Cod, out string? value))
                m.Cod = value;
        }
    }

    /// <summary><c>embPatRestrictRestrict</c>: the isoschizomers removed (<paramref name="isos"/> false) or the duplicates of a site; the list is left sorted by position (and by the name of the enzyme with <paramref name="alpha"/>).</summary>
    public static uint Restrict(MatchList list, uint hits, bool isos, bool alpha)
    {
        var l = list.Inner;
        var tlist = new AjList<EmbossRestrictMatch>();
        var newlist = new AjList<EmbossRestrictMatch>();
        l.Sort(NameCompare);
        uint tc = 0, nc = 0;
        string ps = "";
        EmbossRestrictMatch? m;
        if (hits != 0)
        {
            m = l.Pop()!;
            ps = m.Cod;
            l.Push(m);
        }

        void Collect()
        {
            tlist.Sort(StartCompare);
            tlist.Sort(CutCompare);
            int cut1 = int.MaxValue;
            for (uint i = 0; i < tc; ++i)
            {
                var x = tlist.Pop()!;
                if (cut1 != x.Cut1)
                {
                    cut1 = x.Cut1;
                    newlist.Push(x);
                    ++nc;
                }
            }
        }

        while ((m = l.Pop()) is not null)
        {
            if (m.Cod == ps)
            {
                tlist.Push(m);
                ++tc;
            }
            else
            {
                ps = m.Cod;
                l.Push(m);
                Collect();
                tc = 0;
            }
        }

        Collect();
        hits = nc;
        tlist = new AjList<EmbossRestrictMatch>();
        if (!isos)
        {
            newlist.Sort(StartCompare);
            uint pos = 0;
            if (hits != 0)
            {
                m = newlist.Pop()!;
                pos = m.Start;
                newlist.Push(m);
            }

            tc = nc = 0;

            void Drain()
            {
                tlist.Sort(NameCompare);
                while (tc != 0)
                {
                    var first = tlist.Pop()!;
                    int cut1 = first.Cut1, cut2 = first.Cut2, cut3 = first.Cut3, cut4 = first.Cut4;
                    string pat = first.Pat;
                    l.Push(first);
                    var archetype = first;
                    ++nc;
                    --tc;
                    uint v = 0;
                    for (uint i = 0; i < tc; ++i)
                    {
                        var x = tlist.Pop()!;
                        if (x.Cut1 != cut1 || x.Cut2 != cut2 || x.Cut3 != cut3 || x.Cut4 != cut4 || string.CompareOrdinal(pat, x.Pat) != 0)
                        {
                            tlist.PushAppend(x);
                            ++v;
                        }
                        else
                        {
                            if (archetype.Iso.Length > 0)
                                archetype.Iso += ",";
                            archetype.Iso += x.Cod;
                        }
                    }

                    tc = v;
                }
            }

            while ((m = newlist.Pop()) is not null)
            {
                if (pos == m.Start)
                {
                    tlist.Push(m);
                    ++tc;
                }
                else
                {
                    pos = m.Start;
                    newlist.Push(m);
                    Drain();
                }
            }

            Drain();
            hits = nc;
        }
        else
        {
            while ((m = newlist.Pop()) is not null)
                l.Push(m);
        }

        l.Sort(StartCompare);
        if (alpha)
            SortTwo(l, NameCompare, StartCompare);
        return hits;
    }

    // ajListSortTwo: sorted by the first comparison, every run of equal items by the second
    private static void SortTwo(AjList<EmbossRestrictMatch> list, Comparison<EmbossRestrictMatch> compar1, Comparison<EmbossRestrictMatch> compar2)
    {
        list.Sort(compar1);
        var items = list.Items;
        long len = items.Count;
        if (len < 2)
            return;
        long pos = 0, bas = 0, limit = len - 2;
        while (pos < limit)
        {
            while (compar1(items[(int)pos], items[(int)pos + 1]) == 0)
            {
                ++pos;
                if (pos > limit)
                    break;
            }

            ++pos;
            long n = pos - bas;
            if (n > 1)
            {
                var part = items.GetRange((int)bas, (int)n).OrderBy(x => x, Comparer<EmbossRestrictMatch>.Create(compar2)).ToList();
                for (int k = 0; k < n; k++)
                    items[(int)bas + k] = part[k];
            }

            bas = pos;
        }
    }

    // ---------------------------------------------------------------------------------------------------------------- methylation

    private sealed class Methyl
    {
        public string Name = "", Site = "", Replace = "";
    }

    // patRestrictReadMethyl
    private static List<Methyl> ReadMethyl(string text, Action<string> warn)
    {
        var ret = new List<Methyl>();
        foreach (string line in Lines(text))
        {
            if (line.Length == 0 || line[0] is '#' or '!')
                continue;
            var t = line.Split([' ', '\t', '\n', '\r', '\f', '\v'], StringSplitOptions.RemoveEmptyEntries);
            if (t.Length >= 3)
                throw new InvalidOperationException("patRestrictReadMethyl scans the line with three formats and two arguments: a third word is stored through a pointer that was never given (the reference program dies by a fault or overwrites memory): it has no defined result.");
            if (t.Length != 2)
            {
                warn("Invalid methylation data line: " + line);
                continue;
            }

            string pattern = t[1].ToUpperInvariant();
            var m = new Methyl { Name = t[0].ToUpperInvariant() };
            var site = new StringBuilder();
            var replace = new StringBuilder();
            for (int p = 0; p < pattern.Length; ++p)
            {
                char c = pattern[p];
                if (c == 'M')
                {
                    replace.Append('N');
                    ++p;
                    if (p >= pattern.Length)
                        throw new InvalidOperationException("patRestrictReadMethyl reads the character after a final M, beyond the end of the pattern: the reference program has no defined result.");
                    site.Append(pattern[p]);
                }
                else
                {
                    site.Append(c);
                    replace.Append(c);
                }
            }

            m.Site = site.ToString();
            m.Replace = replace.ToString();
            ret.Add(m);
        }

        return ret;
    }

    // patRestrictMethylMod: the sites of the list replaced in str; the positions of the Ns marked in the other strand rstr
    private static void MethylMod(StringBuilder str, StringBuilder rstr, List<Methyl> methlist, Action<string> warn)
    {
        int slen = str.Length;
        var l = new AjList<EmbossRestrictMatch>();
        for (int i = 0; i < methlist.Count; ++i)
        {
            var md = methlist[i];
            string text = str.ToString();
            int type = GetType(md.Site, out string pattern, out uint m, out bool amino, out bool carboxyl, warn);
            if (type == 0)
                throw new EmbossProgramFatalException("\n   EMBOSS An error in embpat.c at line 1514:\npatRestrictMethylMod: Illegal pattern");
            FuzzSearch(type, pattern, text, l, amino, carboxyl, ref m);
            EmbossRestrictMatch? match;
            while ((match = l.Pop()) is not null)
            {
                for (uint j = 0; j < match.Len; ++j)
                {
                    uint fpos = match.Start + j;
                    if (j >= md.Replace.Length || fpos >= str.Length)
                        throw new InvalidOperationException("patRestrictMethylMod reads the replacement or writes the sequence beyond their ends (heap overflow): the reference program has no defined result.");
                    str[(int)fpos] = md.Replace[(int)j];
                    if (md.Replace[(int)j] == 'N')
                    {
                        int rpos = unchecked(slen - (int)fpos - 1);
                        if (rpos < 0 || rpos >= rstr.Length)
                            throw new InvalidOperationException("patRestrictMethylMod writes the other strand beyond its end (heap overflow): the reference program has no defined result.");
                        rstr[rpos] = 'N';
                    }
                }
            }
        }
    }

    // ---------------------------------------------------------------------------------------------------------------- embPatGetType and the searches without mismatches

    // patAminoCarboxyl
    private static string AminoCarboxyl(string s, out bool amino, out bool carboxyl)
    {
        amino = carboxyl = false;
        var t = new StringBuilder();
        foreach (char c in s)
        {
            if (c is ' ' or '-' or '.')
                continue;
            if (c == '<')
            {
                amino = true;
                continue;
            }

            if (c == '>')
            {
                carboxyl = true;
                continue;
            }

            t.Append(c);
        }

        return t.ToString();
    }

    // patIUBTranslate
    private static string IubTranslate(string pat)
    {
        var o = new StringBuilder();
        bool escape = false;
        foreach (char c in pat)
        {
            if (escape)
            {
                o.Append(c);
                escape = false;
                continue;
            }

            if (c == '\\')
            {
                escape = true;
                continue;
            }

            o.Append(c switch
            {
                'N' => "?",
                'B' => "[TGCBSYK]",
                'D' => "[TGADWRK]",
                'H' => "[TCAHWYM]",
                'K' => "[TGK]",
                'M' => "[CAM]",
                'R' => "[GAR]",
                'S' => "[GCS]",
                'V' => "[GCAVSRM]",
                'W' => "[TAW]",
                'Y' => "[TCY]",
                _ => c.ToString(),
            });
        }

        return o.ToString();
    }

    // patProteinTranslate
    private static string ProteinTranslate(string pat)
    {
        var o = new StringBuilder();
        bool escape = false;
        foreach (char c in pat)
        {
            if (escape)
            {
                o.Append(c);
                escape = false;
                continue;
            }

            if (c == '\\')
            {
                escape = true;
                continue;
            }

            o.Append(c switch { 'X' => "?", 'B' => "[DN]", 'Z' => "[EQ]", 'J' => "[IL]", _ => c.ToString() });
        }

        return o.ToString();
    }

    private static char At(string s, int i) => i >= 0 && i < s.Length ? s[i] : '\0';

    // patParenTest: p points at the character before the '('
    private static bool ParenTest(string s, int p, ref bool repeat, ref bool range, Action<string> warn)
    {
        repeat = true;
        p += 2;
        if (!ScanInt(s[Math.Min(p, s.Length)..], out _))
        {
            warn("Illegal pattern. Missing repeat number");
            return false;
        }

        while (At(s, p) != '\0')
        {
            char c = s[p];
            if (c == ')')
                break;
            if (c is '(' or '[' or '{' or '}' or ']' || char.IsAsciiLetter(c))
            {
                warn("Illegal pattern. Nesting not allowed");
                return false;
            }

            if (c == ',')
            {
                range = true;
                ++p;
                if (!ScanInt(s[Math.Min(p, s.Length)..], out _))
                {
                    warn("Illegal pattern. Missing range number");
                    return false;
                }

                continue;
            }

            ++p;
        }

        if (At(s, p) == '\0')
        {
            warn("Illegal pattern. Missing parenthesis");
            return false;
        }

        return true;
    }

    // patExpandRepeat
    private static bool ExpandRepeat(ref string s, Action<string> warn)
    {
        var t = new StringBuilder();
        int p = 0;
        while (At(s, p) != '\0')
        {
            if (s[p] is '[' or '{')
            {
                int q = p;
                while (!(At(s, p) is ']' or '}'))
                    ++p;
                uint count;
                if (At(s, p + 1) != '(')
                    count = 1;
                else if (!ScanInt(s[Math.Min(p + 2, s.Length)..], out count))
                    count = 0;
                if (count <= 0)
                {
                    warn("Illegal pattern. Bad repeat count");
                    return false;
                }

                for (uint i = 0; i < count; ++i)
                {
                    p = q;
                    while (!(At(s, p) is ']' or '}'))
                        t.Append(s[p++]);
                    t.Append(s[p]);
                }

                if (At(s, p + 1) == '(')
                {
                    while (At(s, p) != ')')
                        ++p;
                }

                ++p;
                continue;
            }

            if (s[p] == '(')
            {
                if (!ScanInt(s[Math.Min(p + 1, s.Length)..], out uint count))
                    count = 0;
                if (count <= 0)
                {
                    warn("Illegal pattern. Bad range number");
                    return false;
                }

                for (uint i = 1; i < count; ++i)
                    t.Append(s[p - 1]);
                while (At(s, p) != ')')
                    ++p;
                ++p;
                continue;
            }

            t.Append(s[p]);
            ++p;
        }

        s = t.ToString();
        return true;
    }

    // embPatClassify (a nucleotide pattern)
    private static bool Classify(string pat, out string cleanpat, out bool amino, out bool carboxyl, out bool fclass, out bool compl, out bool dontcare, out bool range, Action<string> warn, bool protein = false)
    {
        bool repeat = false;
        fclass = compl = dontcare = range = false;
        string tmp = string.Join(' ', pat.Split([' ', '\t', '\n', '\r', '\f', '\v'], StringSplitOptions.RemoveEmptyEntries));
        cleanpat = AminoCarboxyl(tmp, out amino, out carboxyl);
        cleanpat = protein ? ProteinTranslate(EmbossStrOps.Upper(cleanpat)) : IubTranslate(EmbossStrOps.Upper(cleanpat));
        string s = cleanpat;
        int p = 0;
        while (At(s, p) != '\0')
        {
            char c = s[p];
            if (char.IsAsciiLetter(c) || c == '?')
            {
                if (c == '?')
                    dontcare = true;
                if (At(s, p + 1) == '(')
                {
                    if (!ParenTest(s, p, ref repeat, ref range, warn))
                        return false;
                    while (At(s, p) != ')')
                        ++p;
                }

                ++p;
                continue;
            }

            if (c is '[' or '{')
            {
                char close = c == '[' ? ']' : '}';
                if (c == '[')
                    fclass = true;
                else
                    compl = true;
                ++p;
                while (At(s, p) != '\0')
                {
                    char d = s[p];
                    if (d == close)
                        break;
                    string nest = c == '[' ? "([{})" : "([]{)";
                    if (nest.Contains(d, StringComparison.Ordinal) && !(c == '{' && d == '}') && !(c == '[' && d == ']'))
                    {
                        warn(c == '[' ? $"Illegal pattern. Nesting '{d}' in [] not allowed" : $"Illegal pattern. Nesting '{d}' in {{}} not allowed.");
                        return false;
                    }

                    if (!char.IsAsciiLetter(d))
                    {
                        warn($"Illegal pattern. Non alpha character '{d}'");
                        return false;
                    }

                    if (d == (protein ? 'X' : 'N'))
                    {
                        warn(c == '[' ? $"Illegal pattern. Dontcare character '{d}' in []" : $"Illegal pattern. Ambiguous character '{d}' in {{}}");
                        return false;
                    }

                    ++p;
                }

                if (At(s, p) == '\0')
                {
                    warn(c == '[' ? "Illegal pattern. Missing ']'" : "Illegal pattern. Missing '}'");
                    return false;
                }

                if (At(s, p + 1) == '(')
                {
                    if (!ParenTest(s, p, ref repeat, ref range, warn))
                        return false;
                    while (At(s, p) != ')')
                        ++p;
                }

                ++p;
                continue;
            }

            warn($"Illegal character '{c}'");
            return false;
        }

        if (repeat && !range)
        {
            if (!ExpandRepeat(ref s, warn))
                return false;
            cleanpat = s;
        }

        return true;
    }

    // embPatGetType (nucleotide): 1 Boyer-Moore-Horspool, 2 Baeza-Yates-Perleberg, 3 shift-or, 4 shift-or with classes, 5 regular expression, 6 Tarhio-Ukkonen-Bleasby, 7 brute force; 0 for a pattern that is refused
    internal static int GetType(string pattern, out string cleanpat, out uint m, out bool left, out bool right, Action<string> warn, uint mismatch = 0)
    {
        m = 0;
        if (!Classify(pattern, out cleanpat, out left, out right, out bool fclass, out bool compl, out bool dontcare, out bool range, warn))
            return 0;
        string s = cleanpat;
        int p = 0;
        while (At(s, p) != '\0')
        {
            ++p;
            ++m;
            if (At(s, p) == '{')
            {
                while (At(s, p) != '\0' && At(s, p) != '}')
                    ++p;
            }
            else if (At(s, p) == '[')
            {
                while (At(s, p) != '\0' && At(s, p) != ']')
                    ++p;
            }
            else if (At(s, p) == '(')
            {
                while (At(s, p) != ')')
                    ++p;
                --m;
            }
        }

        int plen = cleanpat.Length;
        int type = 0;
        if (!range && !dontcare && !fclass && !compl && mismatch == 0 && plen > 32)
            type = 1;
        else if (mismatch != 0 && !dontcare && !range && !fclass && !compl && plen < 128)
            type = 2;
        else if (!range && !dontcare && !fclass && !compl && mismatch == 0 && plen <= 32)
            type = 3;
        else if (!range && (fclass || compl || dontcare) && mismatch == 0 && m <= 32)
            type = 4;
        else if (mismatch == 0 && (range || m > 32))
            type = 5;
        else if (mismatch != 0 && !range && (fclass || compl))
            type = 6;
        else if ((mismatch != 0 && range) || type == 0)
            type = 7;
        return type;
    }

    /// <summary>A pattern as <c>embPatGetTypeII</c> / <c>embPatCompileII</c> leave it in the <c>AjPPatComp</c> of the pattern list of <c>fuzznuc</c>, <c>fuzzpro</c> and <c>fuzztran</c>.</summary>
    internal sealed class FuzzCompiled
    {
        public string Pattern { get; set; } = "";
        public int Type { get; set; }
        public uint M { get; set; }
        public bool Amino { get; set; }
        public bool Carboxyl { get; set; }
    }

    /// <summary><c>embPatGetTypeII</c> (<paramref name="pattern"/> is the upper-case pattern): 1 Boyer-Moore-Horspool, 2 Baeza-Yates-Perleberg, 3 shift-or, 4 shift-or with classes, 5 regular expression, 6 Tarhio-Ukkonen-Bleasby, 7 brute force; null for a
    /// pattern that is refused (the warnings say why). The real length <c>m</c> counts the elements of the cleaned pattern, a type 5 pattern without mismatches has its <c>N</c> (<c>X</c> of a protein) replaced by <c>?</c> and goes to the brute force when it has one.</summary>
    internal static FuzzCompiled? GetTypeII(string pattern, uint mismatch, bool protein, Action<string> warn)
    {
        if (!Classify(pattern, out string clean, out bool amino, out bool carboxyl, out bool fclass, out bool compl, out bool dontcare, out bool range, warn, protein))
            return null;
        uint m = 0;
        int p = 0;
        while (At(clean, p) != '\0')
        {
            if (clean[p] == '{')
            {
                while (At(clean, p) != '}' && At(clean, p) != '\0')
                    ++p;
            }
            else if (clean[p] == '[')
            {
                while (At(clean, p) != ']' && At(clean, p) != '\0')
                    ++p;
            }

            ++p;
            ++m;
        }

        int plen = clean.Length;
        int type = 0;
        if (!range && !dontcare && !fclass && !compl && mismatch == 0 && plen > 32)
            type = 1;
        else if (mismatch != 0 && !dontcare && !range && !fclass && !compl && plen < 128)
            type = 2;
        else if (!range && !dontcare && !fclass && !compl && mismatch == 0 && plen <= 32)
            type = 3;
        else if (!range && (fclass || compl || dontcare) && mismatch == 0 && m <= 32)
            type = 4;
        else if (mismatch == 0 && (range || m > 32))
        {
            char any = protein ? 'X' : 'N';
            bool isany = clean.Contains(any);
            if (isany)
                clean = clean.Replace(any, '?');
            type = isany ? 7 : 5;
        }
        else if (mismatch != 0 && !range && (fclass || compl))
            type = 6;
        else if ((mismatch != 0 && range) || type == 0)
            type = 7;
        return new FuzzCompiled { Pattern = clean, Type = type, M = m, Amino = amino, Carboxyl = carboxyl };
    }

    /// <summary><c>embPatCompileII</c>: the only failure that does not depend on the tables is the Tarhio-Ukkonen-Bleasby search with as many mismatches as the pattern has elements (<c>ajFatal</c>).</summary>
    /// <exception cref="EmbossProgramFatalException">Type 6 with <c>mismatch &gt;= m</c>.</exception>
    internal static void CompileII(FuzzCompiled c, uint mismatch)
    {
        if (c.Type == 6 && c.M != 0 && mismatch >= c.M)
            throw new EmbossProgramFatalException($"\n   EMBOSS An error in embpat.c at line 5378:\nembPatCompileII: Mismatches ({mismatch}) must be less than the real pattern length ({c.M})");
    }

    /// <summary><c>embPatFuzzSearchAllII</c> on the text of the sequence (<paramref name="begin"/> is the 1-based position of its first residue): the hits in the order of the list the program pops them from (<c>embPatternSeqSearchAll</c> reverses the list of a forward search).</summary>
    internal static List<EmbossRestrictMatch> SearchAllII(FuzzCompiled c, string text, uint begin, uint mismatch, bool reverse, Action<string>? error = null)
    {
        var list = new AjList<EmbossRestrictMatch>();
        uint m = c.M;
        uint hits = FuzzSearch(c.Type, c.Pattern, text, list, c.Amino, c.Carboxyl, ref m, begin, mismatch, true, error);
        c.M = m;
        if (!reverse)
            list.Reverse();
        var result = new List<EmbossRestrictMatch>();
        for (uint i = 0; i < hits; ++i)
        {
            var hit = list.Pop();
            if (hit is null)
                throw new InvalidOperationException("embPatternSeqSearchAll pops more hits than the search pushed (the reference program dereferences a null pointer): it has no defined result.");
            result.Add(hit);
        }

        return result;
    }

    // embPatPushHit
    private static void PushHitPattern(AjList<EmbossRestrictMatch> l, uint pos, uint plen, uint begin, uint mm = 0)
    {
        var hit = new EmbossRestrictMatch { Len = plen, Start = unchecked(pos + begin), End = unchecked(pos + begin + plen - 1), Mm = unchecked((int)mm) };
        if (hit.Start <= hit.End)
            hit.Forward = true;
        l.Push(hit);
    }

    // B09 WP112r2c: the search loops poll the cancellation scope every 65536 positions (a no-op outside a scope)
    private static void PollCancel(uint position)
    {
        if ((position & 0xFFFF) == 0)
            AlignmentCancellation.ThrowIfRequested();
    }

    private static uint Index(char c)
    {
        if (c >= 128)
            throw new InvalidOperationException("embPatFuzzSearch indexes a table of 128 entries by a character above 127 (the reference program reads beyond it): it has no defined result.");
        return c;
    }

    // embPatCompile + embPatFuzzSearch: the hits are pushed on the list, the result is the number the search reports
    internal static uint FuzzSearch(int type, string pattern, string text, AjList<EmbossRestrictMatch> l, bool left, bool right, ref uint m, uint begin = 0, uint mismatch = 0, bool all = false, Action<string>? error = null)
    {
        uint slen = (uint)text.Length;
        uint count = 0;
        switch (type)
        {
            case 1:
                {
                    // embPatBMHInit, embPatBMHSearch
                    uint plen = (uint)pattern.Length;
                    var skip = new uint[256];
                    uint t = plen - 1;
                    for (int i = 0; i < 256; i++)
                        skip[i] = t;
                    for (uint i = 0; i < t; ++i)
                        skip[Index256(pattern[(int)i])] = t - i;
                    bool flag = true;
                    uint i2 = 0 + (plen - 1), jj = plen, j = jj - 1, k = 0;
                    while (flag)
                    {
                        while (jj > 0 && i2 < slen)
                        {
                            PollCancel(i2);
                            k = i2;
                            while (jj > 0 && text[(int)k] == pattern[(int)j])
                            {
                                --k;
                                --j;
                                --jj;
                            }

                            if (jj > 0)
                            {
                                i2 += skip[Index256(text[(int)i2])];
                                jj = plen;
                                j = jj - 1;
                            }
                        }

                        if (jj == 0)
                        {
                            if (left && unchecked(k + 1) != 0)
                                return 0;
                            if (!right || unchecked(k + 1 + plen) == slen)
                            {
                                ++count;
                                PushHitPattern(l, unchecked(k + 1), plen, begin);
                            }
                            i2 = unchecked(0 + (plen - 1) + k + 2);
                            jj = plen;
                            j = jj - 1;
                        }
                        else
                        {
                            flag = false;
                        }
                    }

                    break;
                }

            case 3:
                {
                    // embPatSOInit, embPatSOSearch
                    uint plen = (uint)pattern.Length;
                    var table = new uint[128];
                    Array.Fill(table, ~0u);
                    uint limit = 0;
                    uint bit = 1;
                    foreach (char c in pattern)
                    {
                        table[Index(c)] &= ~bit;
                        limit |= bit;
                        bit <<= 1;
                    }

                    limit = ~(limit >> 1);
                    char first = pattern.Length > 0 ? pattern[0] : '\0';
                    int p = 0;
                    uint initial = ~0u, state;
                    do
                    {
                        while (At(text, p) != '\0' && At(text, p) != first)
                            ++p;
                        state = initial;
                        do
                        {
                            PollCancel((uint)p);
                            state = (state << 1) | table[Index(At(text, p))];
                            if (state < limit)
                            {
                                uint pos = unchecked((uint)((long)p - plen + 1));
                                if (left && pos != 0)
                                    return count;
                                if (!right || pos == unchecked(slen - plen))
                                {
                                    ++count;
                                    PushHitPattern(l, pos, plen, begin);
                                }
                            }

                            ++p;
                        }
                        while (state != initial);
                    }
                    while (At(text, p - 1) != '\0');
                    break;
                }

            case 4:
                {
                    // embPatBYGCInit, embPatBYGSearch
                    var table = new uint[128];
                    uint initval = ~0u, shift = 1, limit = 0;
                    m = 0;
                    int p = 0;
                    while (At(pattern, p) != '\0')
                    {
                        if (pattern[p] == '?')
                        {
                            initval &= ~shift;
                        }
                        else if (pattern[p] == '{')
                        {
                            initval &= ~shift;
                            while (pattern[p] != '}')
                                ++p;
                        }
                        else if (pattern[p] == '[')
                        {
                            while (pattern[p] != ']')
                                ++p;
                        }

                        ++p;
                        ++m;
                        limit |= shift;
                        shift <<= 1;
                    }

                    Array.Fill(table, initval);
                    p = 0;
                    shift = 1;
                    while (At(pattern, p) != '\0')
                    {
                        if (pattern[p] == '{')
                        {
                            ++p;
                            while (pattern[p] != '}')
                            {
                                table[Index(pattern[p])] |= shift;
                                ++p;
                            }
                        }
                        else if (pattern[p] == '[')
                        {
                            ++p;
                            while (pattern[p] != ']')
                            {
                                table[Index(pattern[p])] &= ~shift;
                                ++p;
                            }
                        }
                        else if (pattern[p] != '?')
                        {
                            table[Index(pattern[p])] &= ~shift;
                        }

                        shift <<= 1;
                        ++p;
                    }

                    limit = ~(limit >> 1);
                    uint plen = m;
                    if (slen == 0)
                        throw new InvalidOperationException("embPatBYGSearch looks at the terminating character of an empty text and reports a position before the start: the reference program has no defined result.");
                    uint initial = ~0u, state;
                    int q = 0;
                    do
                    {
                        state = initial;
                        do
                        {
                            PollCancel((uint)q);
                            state = (state << 1) | table[Index(text[q])];
                            if (state < limit)
                            {
                                uint pos = unchecked((uint)((long)q - plen + 1));
                                if (left && pos != 0)
                                    return count;
                                if (!right || pos == unchecked(slen - plen))
                                {
                                    ++count;
                                    PushHitPattern(l, pos, plen, begin);
                                }
                            }

                            ++q;
                        }
                        while (state != initial && At(text, q) != '\0');
                    }
                    while ((uint)q < slen);
                    break;
                }

            case 5:
                {
                    var found = all ? RegexFindAll(pattern, text, left, right, error) : RegexFind(pattern, text, left, right);
                    count = (uint)found.Count;
                    foreach (var (start, length) in found)
                    {
                        uint end = unchecked(length + start - 1);
                        if (left && start != 0)
                        {
                            --count;
                            continue;
                        }

                        if (right && start != unchecked(slen - (end - start + 1)))
                        {
                            --count;
                            continue;
                        }

                        PushHitPattern(l, start, unchecked(end - start + 1), begin);
                    }

                    break;
                }

            case 2:
                try
                {
                    count = BypSearch(pattern, text, l, left, right, mismatch, begin);
                }
                catch (IndexOutOfRangeException)
                {
                    throw new InvalidOperationException("embPatBYPInit / embPatBYPSearch index their tables beyond the end (a mismatch count above the pattern length: wild writes of the reference program): it has no defined result.");
                }

                break;
            case 6:
                {
                    int mi = (int)m;
                    try
                    {
                        var skipm = EmbossTubSearch.Init(pattern, mi, (int)mismatch);
                        foreach (var (start, length, mm) in EmbossTubSearch.Search(pattern, text, skipm, mi, (int)mismatch, left, right))
                        {
                            ++count;
                            PushHitPattern(l, unchecked((uint)start), (uint)length, begin, (uint)mm);
                        }
                    }
                    catch (IndexOutOfRangeException)
                    {
                        throw new InvalidOperationException("embPatTUBInit / embPatTUBSearch index their tables beyond the end (heap overflow of the reference program): it has no defined result.");
                    }

                    break;
                }

            case 7:
                count = BruteForce(text, pattern, left, right, l, begin, mismatch);
                break;
            default:
                throw new InvalidOperationException("embPatFuzzSearch: this type of pattern cannot be searched.");
        }

        return count;
    }

    // embPatMatchFind of the regular expression of a PROSITE pattern: the matches (start, length); the anchors of the amino and carboxyl ends are added
    private static List<(uint Start, uint Length)> RegexFind(string pattern, string text, bool left, bool right)
    {
        string regexp = EmbossMotifPrograms.PrositeToRegExp(pattern);
        string regstr = regexp;
        if (left && !(regexp.Length > 0 && regexp[0] == '^'))
            regstr = "^" + regstr;
        if (right)
            regstr += "$";
        return EmbossMotifPrograms.PatMatchFind(regstr, text);
    }

    // embPatMatchFindAll of the regular expression of a PROSITE pattern (the DFA search: all the matches of a start)
    private static List<(uint Start, uint Length)> RegexFindAll(string pattern, string text, bool left, bool right, Action<string>? error) => EmbossMotifPrograms.PatMatchFindAll(EmbossMotifPrograms.PrositeToRegExp(pattern), text, left, right, error);

    // the count of elements of embPatBYGCInit (m)
    private static uint ClassCount(string pattern)
    {
        uint m = 0;
        int p = 0;
        while (At(pattern, p) != '\0')
        {
            if (pattern[p] == '{')
            {
                while (pattern[p] != '}')
                    ++p;
            }
            else if (pattern[p] == '[')
            {
                while (pattern[p] != ']')
                    ++p;
            }

            ++p;
            ++m;
        }

        return m;
    }

    /// <summary>
    /// <c>embPatVariablePattern</c>: the hits of a pattern with the notations of the library in a text (tfscan); the search is chosen by the pattern as in <c>embPatGetType</c>, but a pattern of up to four residues is searched with shift-or,
    /// the regular expression is made of the pattern as given, and the pattern with <c>(n,m)</c> repeats is searched for the amino end only (the carboxyl end finds nothing). Returns the number of hits.
    /// </summary>
    internal static uint VariablePattern(string pattern, string text, AjList<EmbossRestrictMatch> l, uint mismatch, uint begin, Action<string> warn)
    {
        if (!Classify(pattern, out string clean, out bool amino, out bool carboxyl, out bool fclass, out bool compl, out bool dontcare, out bool range, warn))
            throw new EmbossProgramFatalException("\n   EMBOSS An error in embpat.c at line 4012:\nIllegal pattern");
        uint plen = (uint)clean.Length;
        uint m = 0;
        if (!range && !dontcare && !fclass && !compl && mismatch == 0 && plen > 4)
            return FuzzSearch(1, clean, text, l, amino, carboxyl, ref m, begin);
        if (mismatch != 0 && !dontcare && !range && !fclass && !compl)
            return BypSearch(clean, text, l, amino, carboxyl, mismatch, begin, reset: false);
        if (!range && !dontcare && !fclass && !compl && mismatch == 0)
            return FuzzSearch(3, clean, text, l, amino, carboxyl, ref m, begin);
        m = ClassCount(clean);
        if (!range && (fclass || compl) && mismatch == 0 && m <= 32)
            return FuzzSearch(4, clean, text, l, amino, carboxyl, ref m, begin);
        if (mismatch == 0 && (range || m > 32))
        {
            var found = RegexFind(pattern, text, amino, carboxyl);
            uint n = (uint)found.Count;
            for (int i = 0; i < found.Count; ++i)
            {
                uint start = found[i].Start, end = unchecked(found[i].Length + start - 1);
                if (amino && start != 0)
                {
                    n = 0;
                    break;
                }

                // slen is never set (0): the carboxyl end is only satisfied by a start equal to the negated length
                if (!carboxyl || start == unchecked(0u - (end - start + 1)))
                    PushHitPattern(l, start, unchecked(end - start + 1), begin);
            }

            return n;
        }

        if (mismatch != 0 && !range && (fclass || compl))
            return FuzzSearch(6, clean, text, l, amino, carboxyl, ref m, begin, mismatch);
        return FuzzSearch(7, clean, text, l, amino, carboxyl, ref m, begin, mismatch);
    }

    private static uint Index256(char c)
    {
        if (c >= 128)
            throw new InvalidOperationException("embPatBMHSearch indexes its table of skips by a negative character (the reference program reads before it): it has no defined result.");
        return c;
    }

    // ---------------------------------------------------------------------------------------------------------------- embPatRestrictMatch

    /// <summary>
    /// <c>embPatRestrictMatch</c>: the sites of the enzymes of <paramref name="enzymeFile"/> (REBASE/embossre.enz) in the nucleotides of positions <paramref name="begin"/> .. <paramref name="end"/> (1-based) of <paramref name="sequence"/>,
    /// pushed on <paramref name="list"/>; returns the number of hits.
    /// </summary>
    /// <param name="sequenceName">The name of the sequence.</param>
    /// <param name="sequence">The residues of the whole sequence.</param>
    /// <param name="begin">First position (1-based).</param>
    /// <param name="end">Last position (1-based).</param>
    /// <param name="enzymeFile">The text of the enzyme file.</param>
    /// <param name="methylFile">The text of the data file of the methylation sites (read when <paramref name="methyl"/>).</param>
    /// <param name="enzymes">The comma list of the enzymes (<c>all</c> or names); null for all.</param>
    /// <param name="sitelen">The minimum length of a site.</param>
    /// <param name="plasmid">The sequence is circular.</param>
    /// <param name="ambiguity">Allow ambiguity codes in the sequence.</param>
    /// <param name="min">The minimum number of cuts.</param>
    /// <param name="max">The maximum number of cuts.</param>
    /// <param name="blunt">Report blunt cutters.</param>
    /// <param name="sticky">Report sticky cutters.</param>
    /// <param name="commercial">Only enzymes with a commercial supplier (upper case pattern).</param>
    /// <param name="methyl">Mask the methylation sites.</param>
    /// <param name="list">The list the hits are pushed on.</param>
    /// <param name="warn">The messages of <c>ajWarn</c>.</param>
    public static uint Match(string sequenceName, string sequence, uint begin, uint end, string enzymeFile, string? methylFile, string? enzymes, uint sitelen, bool plasmid, bool ambiguity,
        uint min, uint max, bool blunt, bool sticky, bool commercial, bool methyl, MatchList list, Action<string> warn)
    {
        _ = sequenceName;
        bool isall = true;
        List<string> ea = [];
        if (enzymes is not null)
        {
            ea = EmbossText.ArrCommaList(enzymes);
            if (ea.Count == 0)
                return 0;
        }

        List<Methyl>? methlist = methyl ? ReadMethyl(methylFile ?? "", warn) : null;
        if (enzymes is not null)
        {
            for (int i = 0; i < ea.Count; ++i)
                ea[i] = EmbossStrOps.Upper(new string([.. ea[i].Where(c => c is not (' ' or '\t' or '\n' or '\r'))]));
            isall = string.Equals(ea[0], "all", StringComparison.OrdinalIgnoreCase);
        }

        string substrText = EmbossStrOps.Upper(EmbossProgramBase.SubS(sequence, (long)begin - 1, (long)end - 1));
        var substr = new StringBuilder(substrText);
        uint len = (uint)substr.Length;
        var revstr = new StringBuilder(EmbossNuc.ReverseComplement(substrText));
        if (methyl)
        {
            MethylMod(substr, revstr, methlist!, warn);
            MethylMod(revstr, substr, methlist!, warn);
        }

        string sub = substr.ToString(), rev = revstr.ToString();
        uint plen = len;
        string substrS = sub, revS = rev;
        string binsS = sub, binrS = rev;
        if (plasmid)
        {
            plen <<= 1;
            substrS = sub + sub;
            binsS = sub + sub;
            revS = rev + rev;
            binrS = rev + rev;
        }

        var binstr = new int[plen];
        var binrev = new int[plen];
        for (int i = 0; i < plen; ++i)
        {
            binstr[i] = EmbossNuc.AlphaToBin(binsS[i]);
            binrev[i] = EmbossNuc.AlphaToBin(binrS[i]);
        }

        uint hits = 0;
        var lines = Lines(enzymeFile);
        int next = 0;
        var enz = new Enzyme();
        while (next < lines.Count)
        {
            if (!ReadEntry(enz, lines, ref next))
                continue;
            if (enz.Ncuts == 0)
                continue;
            if (enz.Len < sitelen)
                continue;
            if (!blunt && enz.Blunt != 0)
                continue;
            if (!sticky && enz.Blunt == 0)
                continue;
            bool hassup = enz.Pat.Length > 0 && enz.Pat[0] is >= 'A' and <= 'Z';
            if (!hassup && isall && commercial)
                continue;
            enz.Pat = EmbossStrOps.Upper(enz.Pat);
            if (!isall && !ea.Any(e => string.Equals(e, enz.Cod, StringComparison.OrdinalIgnoreCase)))
                continue;
            hits += Scan(enz, substrS, binstr, revS, binrev, len, ambiguity, plasmid, min, max, begin, list.Inner);
        }

        return hits;
    }

    /// <summary>The table of the data file REBASE/embossre.equ (<c>showseq_read_equiv</c>: the first two words of every line that is not empty or a comment).</summary>
    public static Dictionary<string, string> ReadEquivalents(string text)
    {
        var table = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (string line in Lines(text))
        {
            if (line.Length == 0 || line[0] is '#' or '!')
                continue;
            var t = Tokens(line);
            if (t.Count < 2)
                throw new InvalidOperationException("showseq_read_equiv reads the second word of a line that has only one (a NULL pointer: the reference program dies by a fault): it has no defined result.");
            table[t[0]] = t[1];
        }

        return table;
    }
}
