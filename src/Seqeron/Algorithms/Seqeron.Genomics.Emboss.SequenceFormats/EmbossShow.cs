// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S4144, S1117, S2589, S1905, S4487, IDE0052, IDE0060
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The string operations of <c>ajstr.c</c> that the display library of EMBOSS uses, with their positions (<c>ajCvtSposToPosStart</c>: a negative position counts from the end, one beyond the end is the last character)
/// and their quirks (B09 WP112, F441).
/// </summary>
public static class EmbossStrOps
{
    /// <summary><c>ajCvtSposToPosStart</c>.</summary>
    public static int Spos(int length, int minimum, long position) => EmbossInputSequence.PositionStart(length, minimum, position);

    /// <summary><c>ajStrAppendSubS</c>: the characters from <paramref name="pos1"/> to <paramref name="pos2"/> (clipped); the piece of an empty string is its terminating NUL character (the range is clipped to one position).</summary>
    public static string SubS(string s, long pos1, long pos2) => s.Length == 0 ? "\0" : EmbossProgramBase.SubS(s, pos1, pos2);

    /// <summary><c>ajStrGetCharPos</c> of a string that is held in a buffer: the character at <paramref name="pos"/> (a negative position counts from the end, a position beyond the end is the NUL character).</summary>
    public static char CharPos(StringBuilder s, long pos)
    {
        ulong len = (ulong)s.Length;
        ulong ipos = pos < 0 ? unchecked(len + (ulong)pos) : (ulong)pos;
        if (ipos > len)
            return '\0';
        return ipos == len ? '\0' : s[(int)ipos];
    }

    /// <summary><c>ajStrAppendCountK</c>.</summary>
    public static void AppendCountK(StringBuilder s, char c, ulong count)
    {
        if (count > 1_000_000_000UL)
            throw new InvalidOperationException("The reference program appends a gigantic number of characters to a string (the result depends on the memory of the machine): the program has no defined result.");
        s.Append(c, (int)count);
    }

    /// <summary><c>ajStrPasteS</c> / <c>ajStrPasteMaxC</c>: overwrites the characters at <paramref name="pos"/> when the text fits (nothing happens otherwise).</summary>
    public static bool PasteS(StringBuilder s, long pos, string insert)
    {
        int ibegin = Spos(s.Length, 0, pos);
        if (s.Length == 0)
            return false;
        if ((long)ibegin + insert.Length > s.Length)
            return false;
        for (int i = 0; i < insert.Length; i++)
            s[ibegin + i] = insert[i];
        return true;
    }

    /// <summary><c>ajStrPasteCountK</c>: <paramref name="num"/> characters from <paramref name="pos"/>; a run that does not fit is cut to the length minus one.</summary>
    public static void PasteCountK(StringBuilder s, long pos, char c, ulong num)
    {
        int ibegin = Spos(s.Length, 0, pos);
        ulong iend = (ulong)ibegin + num;
        if (iend > (ulong)s.Length)
            iend = unchecked((ulong)s.Length - 1);
        if (s.Length == 0 && iend != 0)
            throw new InvalidOperationException("ajStrPasteCountK writes characters into an empty string up to the address (length - 1) of an unsigned number: the reference program dies by a fault.");
        for (ulong i = (ulong)ibegin; i < iend; i++)
            s[(int)i] = c;
    }

    /// <summary><c>ajStrFmtLowerSub</c>.</summary>
    public static void FmtLowerSub(StringBuilder s, long pos1, long pos2)
    {
        int ibegin = Spos(s.Length, 0, pos1);
        int iend = Spos(s.Length, ibegin, pos2);
        if (s.Length == 0)
            return;
        for (int i = ibegin; i <= iend; i++)
            s[i] = AsciiLower(s[i]);
    }

    /// <summary><c>ajStrKeepRange</c>.</summary>
    public static void KeepRange(StringBuilder s, long pos1, long pos2)
    {
        int len = s.Length;
        int ibegin = Spos(len, 0, pos1);
        int iend = Spos(len, 0, pos2);
        if (iend == len)
            iend--;
        int ilen = iend < ibegin ? 0 : iend - ibegin + 1;
        if (len == 0)
            ilen = 0;
        if (ilen > 0)
        {
            string piece = s.ToString(ibegin, ilen);
            s.Clear().Append(piece);
        }
        else
        {
            s.Clear();
        }
    }

    /// <summary><c>ajStrInsertS</c>.</summary>
    public static void Insert(StringBuilder s, long pos, string insert)
    {
        int ibegin = Spos(s.Length + 1, 0, pos);
        s.Insert(ibegin, insert);
    }

    /// <summary><c>ajStrExchangeSetCC</c> with one character to exchange.</summary>
    public static void Exchange(StringBuilder s, char from, char to)
    {
        for (int i = 0; i < s.Length; i++)
        {
            if (s[i] == from)
                s[i] = to;
        }
    }

    /// <summary><c>ajStrTrimEndC</c> of blanks.</summary>
    public static void TrimEndBlanks(StringBuilder s)
    {
        int len = s.Length;
        while (len > 0 && s[len - 1] == ' ')
            len--;
        s.Length = len;
    }

    /// <summary><c>toupper</c> of the C locale.</summary>
    public static char AsciiUpper(char c) => c is >= 'a' and <= 'z' ? (char)(c - 32) : c;

    /// <summary><c>tolower</c> of the C locale.</summary>
    public static char AsciiLower(char c) => c is >= 'A' and <= 'Z' ? (char)(c + 32) : c;

    /// <summary><c>ajStrFmtUpper</c>.</summary>
    public static string Upper(string s)
    {
        var sb = new StringBuilder(s.Length);
        foreach (char c in s)
            sb.Append(AsciiUpper(c));
        return sb.ToString();
    }

    /// <summary><c>ajFmtStr("%{width}d", n)</c> and <c>"%-{width}d"</c>.</summary>
    public static string Num(long n, int width, bool left)
    {
        string t = n.ToString(CultureInfo.InvariantCulture);
        return left ? t.PadRight(width) : t.PadLeft(width);
    }
}

/// <summary>A restriction enzyme match of a sequence (<c>EmbPMatMatch</c> of <c>embmat.h</c> as <c>embPatRestrictMatch</c> fills it), as the display library uses it (B09 WP112, F442).</summary>
public sealed class EmbossRestrictMatch
{
    /// <summary>The name of the enzyme (<c>cod</c>), its recognition pattern (<c>pat</c>) and the first base of the site (<c>start</c>, 1-based).</summary>
    public string Cod = "", Pat = "";

    /// <summary>The name of the sequence (<c>seqname</c>), the enzyme details used by <c>remap</c>-like programs (<c>acc</c>, <c>tit</c>), the isoschizomers (<c>iso</c>) and the number of cuts (<c>n</c>).</summary>
    public string SeqName = "", Acc = "", Tit = "", Iso = "";

    public uint Start, End, N, Len;

    /// <summary>The cut positions on the forward (1, 3) and reverse (2, 4) strand and whether the enzyme cuts across the end of a circular sequence.</summary>
    public int Cut1, Cut2, Cut3, Cut4;

    /// <summary>The number of mismatches of a hit of the pattern search (<c>mm</c>).</summary>
    public int Mm;

    public bool Circ12, Circ34, Forward;
}

/// <summary>
/// The sequence display of EMBOSS 6.6.0 (<c>nucleus/embshow.c</c>, Gary Williams): an object that holds a list of things to show one above the other (the sequence, its complement, translations in frames, ticks, numbers of ticks,
/// restriction sites, features, annotation), and prints them in blocks of the width of the display (B09 WP112, F441).
/// </summary>
public sealed class EmbossShow
{
    private enum Kind { Seq, Blank, Tick, Ticknum, Comp, Tran, RE, FT, Note }

    private sealed class Info(Kind kind)
    {
        public readonly Kind Kind = kind;
        public bool Number, ThreeLetter, LcInterOrf, FirstOrf, LastOrf, ShowFrame, Flat, Plasmid;
        public int Frame, OrfMinSize, Sense;
        public IReadOnlyList<EmbossRangeElement> Upper = [], Highlight = [], Regions = [];
        public EmbossTrn? Trn;
        public string? TranSeq;
        public uint TranPos;
        public IReadOnlyList<EmbossRestrictMatch> Matches = [];
        public List<(uint Pos, string Name)>? SiteList;
        public IReadOnlyList<EmbossSeqFeature>? Features;
        public bool HasFeatures;
    }

    private readonly bool _nucleic;
    private readonly uint _start, _end;
    private readonly int _width, _margin, _offset;
    private readonly bool _html;
    private readonly List<Info> _list = [];
    private readonly string _text;
    private readonly EmbossSeqFeatureTable? _fttable;

    /// <summary><c>embShowNew</c>.</summary>
    public EmbossShow(EmbossSeq seq, int begin, int end, int width, int length, int margin, bool html, int offset)
    {
        _text = seq.SeqText;
        _fttable = seq.Fttable;
        _nucleic = EmbossSeqType.IsNuc(seq.Type, _text);
        _start = unchecked((uint)begin);
        _end = unchecked((uint)end);
        _width = width;
        // the page length (length) only decides about form feeds, which the library never throws (see Print)
        _margin = margin;
        _html = html;
        _offset = offset;
    }

    /// <summary><c>embShowAddSeq</c>.</summary>
    public void AddSeq(bool number, bool threeletter, IReadOnlyList<EmbossRangeElement> upperrange, IReadOnlyList<EmbossRangeElement> colour) =>
        _list.Add(new Info(Kind.Seq) { Number = number, ThreeLetter = threeletter, Upper = upperrange, Highlight = colour });

    /// <summary><c>embShowAddBlank</c>.</summary>
    public void AddBlank() => _list.Add(new Info(Kind.Blank));

    /// <summary><c>embShowAddTicks</c>.</summary>
    public void AddTicks() => _list.Add(new Info(Kind.Tick));

    /// <summary><c>embShowAddTicknum</c>.</summary>
    public void AddTicknum() => _list.Add(new Info(Kind.Ticknum));

    /// <summary><c>embShowAddComp</c>.</summary>
    public void AddComp(bool number) => _list.Add(new Info(Kind.Comp) { Number = number });

    /// <summary><c>embShowAddTran</c>.</summary>
    public void AddTran(EmbossTrn trn, int frame, bool threeletter, bool number, IReadOnlyList<EmbossRangeElement>? regions, int orfminsize, bool lcinterorf, bool firstorf, bool lastorf, bool showframe) =>
        _list.Add(new Info(Kind.Tran) { Trn = trn, Frame = frame, ThreeLetter = threeletter, Regions = regions ?? [], Number = number, OrfMinSize = orfminsize, LcInterOrf = lcinterorf, FirstOrf = firstorf, LastOrf = lastorf, ShowFrame = showframe });

    /// <summary><c>embShowAddRE</c>.</summary>
    public void AddRE(int sense, IReadOnlyList<EmbossRestrictMatch> restrictlist, bool plasmid, bool flat) =>
        _list.Add(new Info(Kind.RE) { Sense = sense, Flat = flat, Matches = restrictlist, Plasmid = plasmid });

    /// <summary><c>embShowAddFT</c>.</summary>
    public void AddFT(IReadOnlyList<EmbossSeqFeature>? feat)
    {
        // ajFeattableNewFtable: the features are copied and every tag is checked (and warned about) again
        if (feat is not null && _fttable is not null)
            feat = [.. feat.Select(_fttable.NewFeat)];
        _list.Add(new Info(Kind.FT) { Features = feat, HasFeatures = feat is not null });
    }

    /// <summary><c>embShowAddNote</c>.</summary>
    public void AddNote(IReadOnlyList<EmbossRangeElement> regions) => _list.Add(new Info(Kind.Note) { Regions = regions });

    /// <summary><c>embShowPrint</c>: the text of the display.</summary>
    /// <exception cref="InvalidOperationException">The display is one on which the reference program never stops or dies by a fault.</exception>
    public string Print()
    {
        var o = new StringBuilder();
        uint start = _start;
        uint end = _end;
        uint last = unchecked(start - 1);
        uint pos = start;
        long guard = 0;
        while (pos <= end)
        {
            if (++guard > 5_000_000)
                throw new InvalidOperationException("The display runs over a number of positions that the reference program never reaches the end of: the program has no defined result.");
            last = unchecked(last + (uint)_width);
            if (last >= end)
                last = end;
            var lines = new List<string>();
            FillLines(lines, pos, last);
            // a form feed would be thrown if the lines of the block went over the length of the page: the line counter of the library stays 0, so the condition (count > length && count < length) never holds
            foreach (string line in lines)
                o.Append(line);
            uint next = unchecked(pos + (uint)_width);
            if (next < pos)
                break;                                            // the position wrapped around: the loop ends as the unsigned comparison does not hold any more
            pos = next;
        }

        return o.ToString();
    }

    private void FillLines(List<string> lines, uint pos, uint last)
    {
        foreach (var info in _list)
        {
            switch (info.Kind)
            {
                case Kind.Seq: FillSeq(lines, info, pos, last); break;
                case Kind.Blank: lines.Add("\n"); break;
                case Kind.Tick: FillTicks(lines, pos, last); break;
                case Kind.Ticknum: FillTicknum(lines, pos, last); break;
                case Kind.Comp: FillComp(lines, info, pos, last); break;
                case Kind.Tran: FillTran(lines, info, pos, last); break;
                case Kind.RE:
                    if (_nucleic)
                    {
                        if (info.Flat)
                            FillREflat(lines, info, pos, last);
                        else
                            FillREupright(lines, info, pos, last);
                    }

                    break;
                case Kind.FT: FillFT(lines, info, pos, last); break;
                case Kind.Note: FillNote(lines, info, pos, last); break;
            }
        }
    }

    private void Margin(List<string> lines)
    {
        if (_margin != 0)
            lines.Add(new string(' ', _margin));
    }

    private void MarginNumber(List<string> lines, int number)
    {
        if (_margin != 0)
            lines.Add(EmbossStrOps.Num(number, _margin - 1, false) + " ");
    }

    private static void Pad(List<string> lines, int number)
    {
        if (number > 0)
            lines.Add(new string(' ', number));
    }

    // ---------------------------------------------------------------------------------------------------------------- ranges

    private static bool ElementValues(EmbossRangeElement e, out uint start, out uint end)
    {
        start = unchecked((uint)e.Start);
        end = unchecked((uint)e.End);
        return start >= 1 && end >= 1 && start <= end;
    }

    /// <summary><c>ajRangeElementTypeOverlap</c>: 0 no overlap, 1 the range lies inside the part, 2 it covers the part, 3 and 4 an overlap at one end.</summary>
    internal static int TypeOverlap(IReadOnlyList<EmbossRangeElement> range, int element, uint pos, uint length)
    {
        if (element >= range.Count || !ElementValues(range[element], out uint start, out uint end))
            return 0;
        uint posend = unchecked(pos + length - 1);
        start--;
        end--;
        if (end < pos || start > posend)
            return 0;
        if (start >= pos && end <= posend)
            return 1;
        if (start < pos && end > posend)
            return 2;
        if (start < pos && end >= pos)
            return 3;
        if (start >= pos && end > posend)
            return 4;
        throw new EmbossFatalException("ajRangeElementTypeOverlap error");
    }

    private static uint CountOverlaps(IReadOnlyList<EmbossRangeElement> range, uint pos, uint length)
    {
        uint n = 0;
        for (int i = 0; i < range.Count; i++)
        {
            if (TypeOverlap(range, i, pos, length) != 0)
                n++;
        }

        return n;
    }

    /// <summary><c>embShowUpperRange</c>: the characters of the line that lie in the ranges in upper case.</summary>
    internal static string UpperRange(string line, IReadOnlyList<EmbossRangeElement> upperrange, uint pos)
    {
        var sb = new StringBuilder(line);
        for (int i = 0; i < upperrange.Count; i++)
        {
            uint start = 0, end = 0;
            ElementValues(upperrange[i], out start, out end);
            int value = TypeOverlap(upperrange, i, pos, (uint)sb.Length);
            if (value == 2)
                return EmbossStrOps.Upper(sb.ToString());
            if (value != 0)
            {
                start--;
                end--;
                if (start < pos)
                    start = pos;
                long p = (long)start - pos;
                uint j = start;
                while (p < sb.Length && j <= end)
                {
                    if (j - pos < (uint)sb.Length)
                        sb[(int)p] = EmbossStrOps.AsciiUpper(sb[(int)p]);
                    j++;
                    p++;
                    if (j == 0)
                        break;
                }
            }
        }

        return sb.ToString();
    }

    /// <summary><c>embShowColourRange</c>: the HTML font tags around the ranges.</summary>
    internal static string ColourRange(string line, IReadOnlyList<EmbossRangeElement> colour, uint pos)
    {
        var sb = new StringBuilder(line);
        for (int i = 0; i < colour.Count; i++)
        {
            ElementValues(colour[i], out uint start, out uint end);
            int value = TypeOverlap(colour, i, pos, (uint)sb.Length);
            if (value == 0)
                continue;
            int istart = unchecked((int)(start - pos - 1));
            int iend = unchecked((int)(end - pos - 1));
            if (istart < 0)
                istart = 0;
            if (iend > sb.Length - 1)
                iend = sb.Length - 1;
            string col = colour[i].Text;
            InsertHtml(sb, unchecked((uint)istart), "<font color=" + (col.Length > 0 ? col : "red") + ">");
            InsertHtml(sb, unchecked((uint)(iend + 1)), "</font>");
        }

        return sb.ToString();
    }

    private static void InsertHtml(StringBuilder target, uint pos, string insert)
    {
        int i = 0;
        uint j = 0;
        bool tag = false;
        for (; j < pos && i < target.Length; i++)
        {
            if (!tag)
            {
                if (target[i] == '<')
                    tag = true;
                else
                    j++;
            }
            else if (target[i] == '>')
            {
                tag = false;
            }
        }

        while (i < target.Length && target[i] == '<')
        {
            while (i < target.Length && target[i] != '>')
                i++;
            i++;
        }

        if (i > target.Length)
            i = target.Length;
        target.Insert(i, insert);
    }

    // ---------------------------------------------------------------------------------------------------------------- the three-letter codes

    private static readonly string[] ThreeLetter =
    [
        "Ala", "Asx", "Cys", "Asp", "Glu", "Phe", "Gly", "His", "Ile", "---", "Lys", "Leu", "Met", "Asn", "---", "Pro", "Gln", "Arg", "Ser", "Thr", "---", "Val", "Trp", "Xaa", "Tyr", "Glx",
    ];

    /// <summary><c>embPropCharToThree</c>.</summary>
    internal static string CharToThree(char c)
    {
        int ic = EmbossStrOps.AsciiUpper(c);
        int idx = ic >= 'A' && ic <= 'Z' ? ic - 'A' : 27;
        if (idx > 25)
            throw new InvalidOperationException("embPropIntToThree reads a table of 26 names beyond its end (invalid read): the reference program has no defined result.");
        return ThreeLetter[idx];
    }

    private static bool IsAlpha(char c) => c is >= 'a' and <= 'z' or >= 'A' and <= 'Z';

    /// <summary><c>embPropProtGaps</c>: two blanks after every residue and <paramref name="pad"/> blanks at the start.</summary>
    internal static string ProtGaps(string pep, int pad)
    {
        var sb = new StringBuilder();
        for (int i = 0; i < pad; i++)
            sb.Append(' ');
        foreach (char c in pep)
        {
            if (c == '\0')
                break;
            sb.Append(c).Append("  ");
        }

        return sb.ToString();
    }

    /// <summary><c>embPropProt1to3</c>.</summary>
    internal static string Prot1to3(string pep, int pad)
    {
        var sb = new StringBuilder();
        for (int i = 0; i < pad; i++)
            sb.Append(' ');
        foreach (char c in pep)
        {
            if (c == '\0')
                break;
            if (c == '*')
                sb.Append("***");
            else if (c == '.')
                sb.Append("...");
            else if (c == '-')
                sb.Append("---");
            else if (!IsAlpha(c))
                sb.Append("???");
            else
                sb.Append(CharToThree(c));
        }

        return sb.ToString();
    }

    /// <summary><c>embPropProt1to3Rev</c>.</summary>
    internal static string Prot1to3Rev(string pep, int pad)
    {
        var sb = new StringBuilder();
        int n = 0;
        foreach (char c in pep)
        {
            if (c == '\0')
                break;
            if (c == '*')
                sb.Append("***");
            else if (c == '.')
                sb.Append("...");
            else if (c == '-')
                sb.Append("---");
            else if (!IsAlpha(c))
                sb.Append("???");
            else
            {
                string p3 = CharToThree(c);
                if (n++ != 0)
                {
                    sb.Append(p3[2]).Append(p3[1]).Append(p3[0]);
                }
                else
                {
                    if (pad >= 2)
                        sb.Append(p3[2]);
                    if (pad >= 1)
                        sb.Append(p3[1]);
                    sb.Append(p3[0]);
                }
            }
        }

        return sb.ToString();
    }

    // ---------------------------------------------------------------------------------------------------------------- sequence, ticks, complement

    private void FillSeq(List<string> lines, Info info, uint pos, uint last)
    {
        uint width = unchecked(last - pos + 1);
        if (info.Number)
            MarginNumber(lines, unchecked((int)(pos + (uint)_offset)));
        else
            Margin(lines);
        string line = EmbossStrOps.SubS(_text, (long)pos, (long)last);
        string? line2 = null, line3 = null;
        if (!_nucleic && info.ThreeLetter)
        {
            var l1 = new StringBuilder();
            var l2 = new StringBuilder();
            var l3 = new StringBuilder();
            foreach (char c in line)
            {
                if (c == '*')
                {
                    l1.Append('*');
                    l2.Append('*');
                    l3.Append('*');
                }
                else if (!IsAlpha(c))
                {
                    l1.Append('?');
                    l2.Append('?');
                    l3.Append('?');
                }
                else
                {
                    string p3 = CharToThree(c);
                    l1.Append(p3[0]);
                    l2.Append(p3[1]);
                    l3.Append(p3[2]);
                }
            }

            lines.Add(l1.ToString());
            line2 = l2.ToString();
            line3 = l3.ToString();
        }
        else
        {
            if (CountOverlaps(info.Upper, pos, width) != 0)
                line = UpperRange(line, info.Upper, pos);
            if (_html && CountOverlaps(info.Highlight, pos, width) != 0)
                line = ColourRange(line, info.Highlight, pos);
            lines.Add(line);
        }

        if (info.Number)
        {
            uint seqlen = (uint)_text.Length;
            if (last >= seqlen)
            {
                Pad(lines, unchecked((int)((uint)_width - seqlen + pos)));
                lines.Add(" " + unchecked((int)(seqlen + (uint)_offset - 1)).ToString(CultureInfo.InvariantCulture));
            }
            else
            {
                lines.Add(" " + unchecked((int)(pos + width + (uint)_offset - 1)).ToString(CultureInfo.InvariantCulture));
            }
        }

        lines.Add("\n");
        if (!_nucleic && info.ThreeLetter)
        {
            Margin(lines);
            lines.Add(line2!);
            lines.Add("\n");
            Margin(lines);
            lines.Add(line3!);
            lines.Add("\n");
        }
    }

    private void FillTicks(List<string> lines, uint pos, uint last)
    {
        uint offset = unchecked((uint)_offset);
        uint width = unchecked(last - pos + 1);
        var sb = new StringBuilder();
        for (uint i = unchecked(pos + offset); i < unchecked(pos + offset + width); i++)
        {
            if (i % 10 == 0)
                sb.Append('|');
            else if (i % 5 == 0)
                sb.Append(':');
            else
                sb.Append('-');
            if (sb.Length > 100_000_000)
                throw new InvalidOperationException("The reference program builds a ticks line of an unsigned length beyond memory: the program has no defined result.");
        }

        Margin(lines);
        lines.Add(sb.ToString());
        lines.Add("\n");
    }

    private void FillTicknum(List<string> lines, uint pos, uint last)
    {
        uint offset = unchecked((uint)_offset);
        uint width = unchecked(last - pos + 1);
        Margin(lines);
        uint pad = unchecked(9 - ((pos + offset - 1) % 10));
        if (pad != 0)
            Pad(lines, unchecked((int)pad));
        var sb = new StringBuilder();
        for (uint i = unchecked(pos + offset + pad); i < unchecked(pos + offset + width); i += 10)
            sb.Append(EmbossStrOps.Num(unchecked((int)i), 10, true));
        lines.Add(sb.ToString());
        lines.Add("\n");
    }

    private void FillComp(List<string> lines, Info info, uint pos, uint last)
    {
        uint width = unchecked(last - pos + 1);
        if (!_nucleic)
            return;
        if (info.Number)
            MarginNumber(lines, unchecked((int)(pos + (uint)_offset)));
        else
            Margin(lines);
        string piece = EmbossStrOps.SubS(_text, (long)pos, (long)unchecked(pos + width - 1));
        var sb = new StringBuilder(piece.Length);
        foreach (char c in piece)
            sb.Append(EmbossNuc.Comp(c));
        lines.Add(sb.ToString());
        if (info.Number)
        {
            uint seqlen = (uint)_text.Length;
            if (last >= seqlen)
            {
                Pad(lines, unchecked((int)((uint)_width - seqlen + pos)));
                lines.Add(" " + unchecked((int)(seqlen + (uint)_offset - 1)).ToString(CultureInfo.InvariantCulture));
            }
            else
            {
                lines.Add(" " + unchecked((int)(pos + width + (uint)_offset - 1)).ToString(CultureInfo.InvariantCulture));
            }
        }

        lines.Add("\n");
    }

    // ---------------------------------------------------------------------------------------------------------------- translation

    // ajRangeSeqExtractPep: the translation of the ranges in the frame (the sequence of the ranges is translated from its first base, the peptides of the ranges in the frame are kept)
    private static string RangeExtractPep(IReadOnlyList<EmbossRangeElement> regions, string seq, EmbossTrn trn, int frame)
    {
        int nr = regions.Count;
        if (nr == 0)
            return "";
        var outstr = new StringBuilder();
        uint npos = 0, lastpos = 0, pos;
        if (frame > 0)
        {
            for (int i = 0; i < nr; i++)
            {
                if (!ElementValues(regions[i], out uint st, out uint en))
                    continue;
                outstr.Append(EmbossStrOps.SubS(seq, (long)st - 1, (long)en - 1));
            }

            string pepstr = trn.SeqOrig(outstr.ToString(), 1, false);
            outstr.Clear();
            for (int i = 0; i < nr; i++)
            {
                if (!ElementValues(regions[i], out uint st, out uint en))
                    continue;
                uint shift = npos % 3;
                uint rlen = unchecked(en - st + 1);
                npos = unchecked(npos + rlen);
                pos = unchecked(npos - 1) / 3;
                if (frame % 3 == (unchecked((int)st) - (int)shift) % 3 && pos >= lastpos)
                    outstr.Append(EmbossStrOps.SubS(pepstr, lastpos, pos));
                lastpos = pos >= lastpos ? pos + 1 : pos;
            }

            return outstr.ToString();
        }

        if (frame < 0)
        {
            for (int i = nr; i > 0; i--)
            {
                if (!ElementValues(regions[i - 1], out uint st, out uint en))
                    continue;
                outstr.Append(EmbossStrOps.SubS(seq, (long)st - 1, (long)en - 1));
            }

            string pepstr = trn.SeqOrig(outstr.ToString(), -1, false);
            outstr.Clear();
            for (int i = 0; i < nr; i++)
            {
                if (!ElementValues(regions[i], out uint st, out uint en))
                    continue;
                uint rlen = unchecked(en - st + 1);
                npos = unchecked(npos + rlen);
                pos = unchecked(npos - 1) / 3;
                if ((-frame) % 3 == unchecked((int)st) % 3 && pos >= lastpos)
                    outstr.Append(EmbossStrOps.SubS(pepstr, lastpos, pos));
                lastpos = pos >= lastpos ? pos + 1 : pos;
            }

            return outstr.ToString();
        }

        return "";
    }

    // ajRangeSeqStuffPep: blanks that align the peptide of the ranges to the bases of the ranges
    private static string RangeStuffPep(IReadOnlyList<EmbossRangeElement> regions, string seq, int frame)
    {
        int nr = regions.Count;
        if (nr == 0)
            return seq;
        var outstr = new StringBuilder();
        uint lasten = 0, lastst = 0, nbases = 0;
        int lastframe = 0;
        if (frame > 0)
        {
            for (int i = 0; i < nr; i++)
            {
                if (!ElementValues(regions[i], out uint st, out uint en))
                    continue;
                uint shift = nbases % 3;
                nbases = unchecked(nbases + en - st + 1);
                if (frame % 3 != (unchecked((int)st) - (int)shift) % 3)
                    continue;
                st--;
                en--;
                uint len = unchecked(en - st);
                for (uint j = lasten; j < st; j++)
                    outstr.Append(' ');
                if (shift != 0 && frame != lastframe)
                {
                    for (uint j = 3; j > shift; j--)
                        outstr.Append(' ');
                }

                outstr.Append(EmbossStrOps.SubS(seq, lastst, (long)unchecked(lastst + len)));
                lastst = unchecked(lastst + len + 1);
                lasten = unchecked(en + 1);
                lastframe = frame;
            }

            return outstr.ToString();
        }

        if (frame < 0)
        {
            var chars = seq.ToCharArray();
            Array.Reverse(chars);
            seq = new string(chars);
            for (int i = nr; i > 0; i--)
            {
                if (!ElementValues(regions[i - 1], out uint st, out uint en))
                    continue;
                if ((-frame) % 3 != unchecked((int)st) % 3)
                    continue;
                st--;
                en--;
                uint len = unchecked(en - st);
                for (uint j = lasten; j < st; j++)
                    outstr.Append(' ');
                outstr.Append(EmbossStrOps.SubS(seq, lastst, (long)unchecked(lastst + len)));
                lastst = unchecked(lastst + len + 1);
                lasten = unchecked(en + 1);
            }

            return outstr.ToString();
        }

        return seq;
    }

    private void FillTran(List<string> lines, Info info, uint pos, uint last)
    {
        if (!_nucleic)
            return;
        if (info.TranSeq is null)
        {
            int frame;
            string tran;
            if (info.Regions.Count > 0)
            {
                frame = info.Frame;
                const int framepad = 0;
                _fttable?.NewFtable(); // ajSeqNewSeq(thys->seq) copies the feature table of the sequence: every tag is checked (and warned about) again
                tran = RangeExtractPep(info.Regions, _text, info.Trn!, frame);
                tran = info.ThreeLetter ? Prot1to3(tran, framepad) : ProtGaps(tran, framepad);
                tran = RangeStuffPep(info.Regions, tran, frame);
                info.TranSeq = tran;
            }
            else
            {
                frame = info.Frame;
                if (frame < 0)
                    frame = 3 - frame;
                tran = info.Trn!.SeqOrig(_text, frame, false);
                int framepad = 0;
                if (frame is 1 or 5)
                    framepad = 0;
                else if (frame is 2 or 6)
                    framepad = 1;
                else if (frame is 3 or 4)
                    framepad = 2;
                int orflast = -1;
                var transeq = new StringBuilder(tran);
                uint minimum = unchecked((uint)(info.OrfMinSize + 1));
                if (frame < 4)
                {
                    uint i;
                    for (i = 0; i < (uint)transeq.Length; i++)
                    {
                        if (transeq[(int)i] == '*')
                        {
                            if (unchecked(i - (uint)orflast) < minimum)
                            {
                                if (!(info.FirstOrf && orflast == -1))
                                {
                                    int j = orflast + 1;
                                    if (info.LcInterOrf)
                                        EmbossStrOps.FmtLowerSub(transeq, j, unchecked((uint)(i - 1)));
                                    else
                                        EmbossStrOps.PasteCountK(transeq, j, '-', unchecked((uint)(i - (uint)j)));
                                }
                            }

                            orflast = (int)i;
                        }
                    }

                    if (i == (uint)transeq.Length && !info.LastOrf && unchecked(i - (uint)orflast) < minimum)
                    {
                        int j = orflast + 1;
                        if (info.LcInterOrf)
                            EmbossStrOps.FmtLowerSub(transeq, j, unchecked((uint)(i - 1)));
                        else
                            EmbossStrOps.PasteCountK(transeq, j, '-', unchecked((uint)(i - (uint)j)));
                    }
                }
                else
                {
                    uint i;
                    for (i = 0; i < (uint)transeq.Length; i++)
                    {
                        if (transeq[(int)i] == '*')
                        {
                            if (unchecked(i - (uint)orflast) < minimum && !(info.LastOrf && orflast == -1))
                            {
                                int j = orflast + 1;
                                if (info.LcInterOrf)
                                    EmbossStrOps.FmtLowerSub(transeq, j, unchecked((uint)(i - 1)));
                                else
                                    EmbossStrOps.PasteCountK(transeq, j, '-', unchecked((uint)(i - (uint)j)));
                            }

                            orflast = (int)i;
                        }
                    }

                    if (i == (uint)tran.Length && !info.FirstOrf && unchecked(i - (uint)orflast) < minimum)
                    {
                        int j = orflast + 1;
                        if (info.LcInterOrf)
                            EmbossStrOps.FmtLowerSub(transeq, j, unchecked((uint)(i - 1)));
                        else
                            EmbossStrOps.PasteCountK(transeq, j, '-', unchecked((uint)(i - (uint)j)));
                    }
                }

                tran = transeq.ToString();
                if (info.ThreeLetter)
                    tran = info.Frame > 0 ? Prot1to3(tran, framepad) : Prot1to3Rev(tran, framepad);
                else
                    tran = ProtGaps(tran, framepad);
                info.TranSeq = tran;
            }
        }

        string tr = info.TranSeq!;
        string linestr = pos < (uint)tr.Length ? EmbossStrOps.SubS(tr, (long)pos, (long)last) : "";
        var line = new StringBuilder(linestr);
        uint startpos = info.TranPos;
        uint endpos = info.TranPos;
        uint linepos;
        for (linepos = 0; linepos < (uint)line.Length; linepos++)
        {
            if (line[(int)linepos] is >= 'A' and <= 'Z')
                info.TranPos++;
        }

        for (; linepos < (uint)_width; linepos++)
            line.Append(' ');
        if (info.TranPos != endpos)
            startpos++;
        if (info.Number)
            MarginNumber(lines, unchecked((int)startpos));
        else
            Margin(lines);
        lines.Add(line.ToString());
        if (info.Number)
            lines.Add(" " + unchecked((int)info.TranPos).ToString(CultureInfo.InvariantCulture));
        if (info.ShowFrame)
        {
            int frame = info.Frame;
            if (frame < 0)
                frame = 3 - frame;
            lines.Add("F".PadLeft(4) + frame.ToString(CultureInfo.InvariantCulture));
        }

        lines.Add("\n");
    }

    // ---------------------------------------------------------------------------------------------------------------- over-printing

    // showOverPrint: ajint start, size_t arithmetic (a negative start is a huge unsigned number)
    private static void OverPrint(StringBuilder target, int start, string insert)
    {
        ulong sum = unchecked((ulong)(long)start + (ulong)insert.Length);
        if ((ulong)target.Length < sum)
            EmbossStrOps.AppendCountK(target, ' ', sum - (ulong)target.Length);
        EmbossStrOps.PasteS(target, start, insert);
    }

    private static bool LineIsClear(StringBuilder line, int start, int end)
    {
        int len = line.Length - 1;
        if (len < end)
            EmbossStrOps.AppendCountK(line, ' ', (ulong)((long)end - len));
        for (long i = start; i <= end; i++)
        {
            if (EmbossStrOps.CharPos(line, i) != ' ')
                return false;
        }

        return true;
    }

    // ---------------------------------------------------------------------------------------------------------------- restriction sites

    private void FillREupright(List<string> lines, Info info, uint pos, uint last)
    {
        var linelist = new List<StringBuilder>();
        var baseline = new StringBuilder();
        if (info.SiteList is null)
        {
            info.SiteList = [];
            foreach (var m in info.Matches)
            {
                int cut = info.Sense == 1 ? m.Cut1 : m.Cut2;
                cut--;
                info.SiteList.Add((unchecked((uint)cut), m.Cod));
                cut = info.Sense == 1 ? m.Cut3 : m.Cut4;
                if (cut != 0)
                {
                    cut--;
                    info.SiteList.Add((unchecked((uint)cut), m.Cod));
                }
            }

            // ajListSort: stable; descending by position, then by the length of the name
            info.SiteList = [.. info.SiteList.OrderBy(s => s, Comparer<(uint Pos, string Name)>.Create((a, b) =>
            {
                int res = unchecked((int)(b.Pos - a.Pos));
                if (res == 0)
                    res = b.Name.Length - a.Name.Length;
                return res;
            }))];
        }

        foreach (var (spos, name) in info.SiteList)
        {
            uint cut = spos;
            if (cut >= pos && cut <= last)
            {
                cut -= pos;
                OverPrint(baseline, unchecked((int)cut), "|");
                bool freespace = false;
                for (int ln = linelist.Count; ln > 0; ln--)
                {
                    var line = linelist[0];
                    linelist.RemoveAt(0);
                    if (!freespace)
                    {
                        if (LineIsClear(line, unchecked((int)cut), unchecked((int)(cut + (uint)name.Length))))
                        {
                            OverPrint(line, unchecked((int)cut), name);
                            freespace = true;
                        }
                        else if (cut < (uint)line.Length && line[(int)cut] == ' ')
                        {
                            OverPrint(line, unchecked((int)cut), "|");
                        }
                    }

                    linelist.Add(line);
                }

                if (!freespace)
                {
                    var newline = new StringBuilder();
                    OverPrint(newline, unchecked((int)cut), name);
                    linelist.Add(newline);
                }
            }
        }

        EmbossStrOps.Exchange(baseline, '|', info.Sense == 1 ? '\\' : '/');
        linelist.Insert(0, baseline);
        if (info.Sense == 1)
            linelist.Reverse();
        foreach (var line in linelist)
        {
            Margin(lines);
            lines.Add(line.ToString());
            lines.Add("\n");
        }
    }

    private void FillREflat(List<string> lines, Info info, uint pos, uint last)
    {
        uint width = unchecked(last - pos + 1);
        var linelist = new List<StringBuilder>();
        foreach (var m in info.Matches)
        {
            int cut1 = m.Cut1;
            int cut2 = m.Cut2 + 1;
            int cut3 = m.Cut3;
            int cut4 = m.Cut4;
            if (m.Cut4 != 0)
                cut4++;
            uint bas = m.Start;
            uint start = bas;
            if (info.Sense == 1)
            {
                if (info.Plasmid || !m.Circ12)
                {
                    if (cut1 < (int)start)
                        start = unchecked((uint)cut1);
                }

                if (info.Plasmid || !m.Circ34)
                {
                    if (cut3 != 0 && cut3 < (int)start)
                        start = unchecked((uint)cut3);
                }
            }
            else
            {
                if (info.Plasmid || !m.Circ12)
                {
                    if (cut2 < (int)start)
                        start = unchecked((uint)cut2);
                }

                if (info.Plasmid || !m.Circ34)
                {
                    if (cut4 != 0 && cut4 < (int)start)
                        start = unchecked((uint)cut4);
                }
            }

            uint end = unchecked(bas + (uint)m.Pat.Length - 1);
            uint nameend = unchecked(bas + (uint)m.Cod.Length - 1);
            if (info.Sense == 1)
            {
                if (info.Plasmid || !m.Circ12)
                {
                    if (cut1 > (int)end)
                        end = unchecked((uint)cut1);
                }

                if (info.Plasmid || !m.Circ34)
                {
                    if (cut3 != 0 && cut3 > (int)end)
                        end = unchecked((uint)cut3);
                }
            }
            else
            {
                if (info.Plasmid || !m.Circ12)
                {
                    if (cut2 > (int)end)
                        end = unchecked((uint)cut2);
                }

                if (info.Plasmid || !m.Circ34)
                {
                    if (cut4 != 0 && cut4 > (int)end)
                        end = unchecked((uint)cut4);
                }
            }

            start--;
            end--;
            bas--;
            nameend--;
            if (!(start <= last && end >= pos))
                continue;

            var sitestr = new StringBuilder();
            EmbossStrOps.AppendCountK(sitestr, '.', unchecked(end - start + 1));
            if (nameend > end)
                EmbossStrOps.AppendCountK(sitestr, '*', unchecked(nameend - end));
            uint ii;
            for (ii = unchecked(bas - start); ii < unchecked(bas - start + (uint)m.Pat.Length); ii++)
                EmbossStrOps.PasteCountK(sitestr, unchecked((int)ii), '=', 1);
            if (info.Sense == 1)
            {
                if (info.Plasmid || !m.Circ12)
                    EmbossStrOps.PasteCountK(sitestr, unchecked(cut1 - (int)start - 1), '>', 1);
                if ((info.Plasmid || !m.Circ34) && cut3 != 0)
                    EmbossStrOps.PasteCountK(sitestr, unchecked(cut3 - (int)start - 1), '>', 1);
            }
            else
            {
                if (info.Plasmid || !m.Circ12)
                    EmbossStrOps.PasteCountK(sitestr, unchecked(cut2 - (int)start - 1), '<', 1);
                if ((info.Plasmid || !m.Circ34) && cut4 != 0)
                    EmbossStrOps.PasteCountK(sitestr, unchecked(cut4 - (int)start - 1), '<', 1);
            }

            var namestr = new StringBuilder();
            EmbossStrOps.AppendCountK(namestr, '*', unchecked(end - start + 1));
            if (nameend > end)
                EmbossStrOps.AppendCountK(namestr, '*', unchecked(nameend - end));
            EmbossStrOps.PasteS(namestr, unchecked((int)(bas - start)), m.Cod);

            if (start >= pos && end <= last)
            {
                sitestr.Append('*');
                sitestr.Append('*');
            }
            else if (start < pos && end <= last)
            {
                EmbossStrOps.KeepRange(sitestr, unchecked((int)(pos - start)), sitestr.Length - 1);
                sitestr.Append("**");
                if (bas < pos)
                {
                    namestr.Clear().Append(m.Cod).Append("**");
                    EqualiseLength(namestr, sitestr);
                }
                else
                {
                    EmbossStrOps.KeepRange(namestr, unchecked((int)(pos - start)), namestr.Length - 1);
                }

                start = pos;
            }
            else if (start >= pos && end > last)
            {
                EmbossStrOps.KeepRange(sitestr, 0, unchecked((int)(last - start)));
                if (bas > last)
                {
                    namestr.Clear().Append(m.Cod).Append("**");
                    EqualiseLength(namestr, sitestr);
                }

                end = last;
            }
            else if (start < pos && end > last)
            {
                EmbossStrOps.KeepRange(sitestr, unchecked((int)(pos - start)), unchecked((int)(last - start)));
                if (bas < pos)
                {
                    namestr.Clear().Append(m.Cod).Append("**");
                    EqualiseLength(namestr, sitestr);
                }
                else
                {
                    EmbossStrOps.KeepRange(namestr, unchecked((int)(pos - start)), namestr.Length - 1);
                }

                start = pos;
                end = last;
            }
            else
            {
                continue;
            }

            bool freespace = false;
            for (int ln = linelist.Count; ln > 0; ln--)
            {
                var line = linelist[0];
                var line2 = linelist[1];
                linelist.RemoveRange(0, 2);
                if (!freespace && LineIsClear(line, unchecked((int)(start - pos)), unchecked((int)(end - pos))))
                {
                    OverPrint(line, unchecked((int)(start - pos)), sitestr.ToString());
                    OverPrint(line2, unchecked((int)(start - pos)), namestr.ToString());
                    freespace = true;
                }

                linelist.Add(line);
                linelist.Add(line2);
            }

            if (!freespace)
            {
                var line = new StringBuilder();
                EmbossStrOps.AppendCountK(line, ' ', width);
                var line2 = new StringBuilder();
                EmbossStrOps.AppendCountK(line2, ' ', width);
                OverPrint(line, unchecked((int)(start - pos)), sitestr.ToString());
                OverPrint(line2, unchecked((int)(start - pos)), namestr.ToString());
                linelist.Add(line);
                linelist.Add(line2);
            }
        }

        if (info.Sense == 1)
            linelist.Reverse();
        foreach (var line in linelist)
        {
            EmbossStrOps.Exchange(line, '*', ' ');
            EmbossStrOps.TrimEndBlanks(line);
            Margin(lines);
            lines.Add(line.ToString());
            lines.Add("\n");
        }
    }

    private static void EqualiseLength(StringBuilder namestr, StringBuilder sitestr)
    {
        if (namestr.Length < sitestr.Length)
            EmbossStrOps.AppendCountK(namestr, '*', (ulong)(sitestr.Length - namestr.Length));
        if (namestr.Length > sitestr.Length)
            EmbossStrOps.AppendCountK(sitestr, '*', (ulong)(namestr.Length - sitestr.Length));
    }

    // ---------------------------------------------------------------------------------------------------------------- features and annotation

    private static string TagText(EmbossSeqFeature feat)
    {
        var sb = new StringBuilder();
        foreach (var (name, value) in feat.Tags)
        {
            if (name == "translation")
                continue;
            if (value.Length > 0)
                sb.Append(' ').Append(name).Append("=\"").Append(value).Append('"');
            else
                sb.Append(' ').Append(name);
        }

        return sb.ToString();
    }

    private void FillFT(List<string> lines, Info info, uint pos, uint last)
    {
        uint width = unchecked(last - pos + 1);
        var linelist = new List<StringBuilder>();
        if (!info.HasFeatures)
            return;
        foreach (var gf in info.Features!)
        {
            if (gf.Flags.HasFlag(EmbossLocationBits.RemoteId))
                continue;
            if (EmbossFeatureVocab.TypeExternal((gf.Protein ? EmbossFeatureVocab.Protein : EmbossFeatureVocab.Dna).Types, gf.Type) == "source")
                continue;
            uint gstart = unchecked((uint)gf.GetStart());
            uint gend = unchecked((uint)gf.GetEnd());
            if (pos >= gend || last <= gstart)
                continue;
            var namestr = new StringBuilder(EmbossFeatureVocab.TypeExternal((gf.Protein ? EmbossFeatureVocab.Protein : EmbossFeatureVocab.Dna).Types, gf.Type));
            namestr.Append(TagText(gf));
            uint start = unchecked(gstart - 1) < pos ? pos : unchecked(gstart - 1);
            uint end = unchecked(gend - 1) > last ? last : unchecked(gend - 1);
            uint namestart = start;
            uint nameend = unchecked(start + (uint)namestr.Length - 1);
            if (nameend > unchecked(last + (uint)_margin))
            {
                if ((uint)namestr.Length > unchecked(end - pos + 1))
                {
                    namestart = pos;
                    nameend = unchecked(pos + (uint)namestr.Length - 1);
                    if (nameend > unchecked((uint)_width - 1 + (uint)_margin))
                    {
                        uint cut = unchecked((uint)_width - 1 + (uint)_margin);
                        if (cut < (uint)namestr.Length)
                            namestr.Length = (int)cut;
                        nameend = unchecked(pos + (uint)_width - 1 + (uint)_margin);
                    }
                }
                else
                {
                    namestart = unchecked(end - (uint)namestr.Length + 1);
                    nameend = unchecked(namestart + (uint)namestr.Length - 1);
                }
            }

            if (end > nameend)
            {
                EmbossStrOps.AppendCountK(namestr, '*', unchecked(end - nameend));
                nameend = end;
            }

            EmbossStrOps.AppendCountK(namestr, '*', 2);
            nameend += 2;
            var linestr = new StringBuilder();
            EmbossStrOps.AppendCountK(linestr, '=', unchecked(end - start + 1));
            if (unchecked(gstart - 1) >= pos)
                EmbossStrOps.PasteCountK(linestr, 0, '|', 1);
            if (unchecked(gend - 1) <= last)
                EmbossStrOps.PasteCountK(linestr, unchecked((int)(end - start)), '|', 1);

            bool freespace = false;
            for (int ln = linelist.Count; ln > 0; ln -= 2)
            {
                var line = linelist[0];
                var line2 = linelist[1];
                linelist.RemoveRange(0, 2);
                if (!freespace)
                {
                    if (LineIsClear(line2, unchecked((int)(start - pos)), unchecked((int)(end - pos))) && LineIsClear(line2, unchecked((int)(namestart - pos)), unchecked((int)(nameend - pos))))
                    {
                        OverPrint(line, unchecked((int)(start - pos)), linestr.ToString());
                        OverPrint(line2, unchecked((int)(namestart - pos)), namestr.ToString());
                        freespace = true;
                    }
                }

                linelist.Add(line);
                linelist.Add(line2);
            }

            if (!freespace)
            {
                var line = new StringBuilder();
                EmbossStrOps.AppendCountK(line, ' ', width);
                var line2 = new StringBuilder();
                EmbossStrOps.AppendCountK(line2, ' ', width);
                OverPrint(line, unchecked((int)(start - pos)), linestr.ToString());
                OverPrint(line2, unchecked((int)(namestart - pos)), namestr.ToString());
                linelist.Add(line);
                linelist.Add(line2);
            }
        }

        EmitLines(lines, linelist);
    }

    private void EmitLines(List<string> lines, List<StringBuilder> linelist)
    {
        foreach (var line in linelist)
        {
            EmbossStrOps.Exchange(line, '*', ' ');
            EmbossStrOps.TrimEndBlanks(line);
            Margin(lines);
            lines.Add(line.ToString());
            lines.Add("\n");
        }
    }

    private void FillNote(List<string> lines, Info info, uint pos, uint last)
    {
        uint width = unchecked(last - pos + 1);
        var linelist = new List<StringBuilder>();
        if (info.Regions.Count > 0)
        {
            for (int count = 0; count < info.Regions.Count; count++)
            {
                uint rstart = unchecked((uint)info.Regions[count].Start);
                uint rend = unchecked((uint)info.Regions[count].End);
                ElementValues(info.Regions[count], out uint vs, out uint ve);
                if (vs >= 1 && ve >= 1 && vs <= ve)
                {
                    rstart = vs;
                    rend = ve;
                }

                if (pos >= rend || last <= rstart)
                    continue;
                var namestr = new StringBuilder(info.Regions[count].Text);
                uint start = unchecked(rstart - 1) < pos ? pos : unchecked(rstart - 1);
                uint end = unchecked(rend - 1) > last ? last : unchecked(rend - 1);
                uint namestart = start;
                uint nameend = unchecked(start + (uint)namestr.Length - 1);
                if (nameend > unchecked(last + (uint)_margin))
                {
                    if ((uint)namestr.Length > unchecked(end - pos + 1))
                    {
                        namestart = pos;
                        nameend = unchecked(pos + (uint)namestr.Length - 1);
                        if (nameend > unchecked(width - 1 + (uint)_margin))
                        {
                            uint cut = unchecked(width - 1 + (uint)_margin);
                            if (cut < (uint)namestr.Length)
                                namestr.Length = (int)cut;
                            nameend = unchecked(last + (uint)_margin);
                        }
                    }
                    else
                    {
                        namestart = unchecked(end - (uint)namestr.Length + 1);
                        nameend = unchecked(namestart + (uint)namestr.Length - 1);
                    }
                }

                if (end > nameend)
                {
                    EmbossStrOps.AppendCountK(namestr, '*', unchecked(end - nameend));
                    nameend = end;
                }

                EmbossStrOps.AppendCountK(namestr, '*', 2);
                nameend += 2;
                var linestr = new StringBuilder();
                EmbossStrOps.AppendCountK(linestr, '-', unchecked(end - start + 1));
                if (unchecked(rstart - 1) >= pos)
                    EmbossStrOps.PasteCountK(linestr, 0, '|', 1);
                if (unchecked(rend - 1) <= last)
                    EmbossStrOps.PasteCountK(linestr, unchecked((int)(end - start)), '|', 1);

                bool freespace = false;
                for (int ln = linelist.Count; ln > 0; ln -= 2)
                {
                    var line = linelist[0];
                    var line2 = linelist[1];
                    linelist.RemoveRange(0, 2);
                    if (!freespace)
                    {
                        if (LineIsClear(line2, unchecked((int)(start - pos)), unchecked((int)(end - pos))) && LineIsClear(line2, unchecked((int)(namestart - pos)), unchecked((int)(nameend - pos))))
                        {
                            OverPrint(line, unchecked((int)(start - pos)), linestr.ToString());
                            OverPrint(line2, unchecked((int)(namestart - pos)), namestr.ToString());
                            freespace = true;
                        }
                    }

                    linelist.Add(line);
                    linelist.Add(line2);
                }

                if (!freespace)
                {
                    var line = new StringBuilder();
                    EmbossStrOps.AppendCountK(line, ' ', width);
                    var line2 = new StringBuilder();
                    EmbossStrOps.AppendCountK(line2, ' ', width);
                    OverPrint(line, unchecked((int)(start - pos)), linestr.ToString());
                    OverPrint(line2, unchecked((int)(namestart - pos)), namestr.ToString());
                    linelist.Add(line);
                    linelist.Add(line2);
                }
            }
        }

        EmitLines(lines, linelist);
    }
}
