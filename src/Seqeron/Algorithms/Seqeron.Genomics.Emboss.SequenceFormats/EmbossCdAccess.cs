// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S107, S3776, S1121, S3358, S1066, S1854, S2325, S3923

using System.Text;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Infrastructure;

/// <summary>One file of an EMBL CD-ROM index (<c>TextPCdFile</c>): the bytes, the header (300 bytes: the size of the file, the number of records, the size of a record, ...) and the records after it.</summary>
public sealed class EmbossCdFile
{
    private readonly byte[] _data;

    public EmbossCdFile(byte[] data)
    {
        _data = data;
        // textCdReadHeader: FileSize (uint), NRecords (uint), RecSize (int16)
        NRecords = _data.Length >= 8 ? BitConverter.ToUInt32(_data, 4) : 0;
        RecSize = _data.Length >= 10 ? BitConverter.ToInt16(_data, 8) : (short)0;
    }

    public uint NRecords { get; }

    public short RecSize { get; }

    // seqCdFileSeek: 300 + ipos * RecSize in 32-bit arithmetic
    internal int Pos(uint ipos) => unchecked(300 + (int)(ipos * (uint)RecSize));

    // fread: the bytes from `pos` the file has, at most `count`, over the start of `target`; what it does not have stays
    internal int Read(long pos, Span<byte> target, int count)
    {
        int n = pos < 0 || pos >= _data.Length ? 0 : (int)Math.Min(Math.Max(0, count), _data.Length - pos);
        if (n > 0)
            _data.AsSpan((int)pos, n).CopyTo(target);
        return n;
    }

    /// <summary>
    /// The names of the divisions as <c>textCdQryOpen</c> / <c>seqCdQryOpen</c> read them one record after another (the code, an int16, and <c>RecSize - 2</c> characters) into one buffer: what a file that is shorter than it says
    /// does not have stays in the buffer (<c>ajReadbinCharTrim</c>).
    /// </summary>
    public IEnumerable<string> DivisionNames()
    {
        var buffer = NewNameBuffer();
        for (uint i = 0; i < NRecords; i++)
            yield return DivisionName(i, buffer, true);
    }

    /// <summary>A buffer for the name of a division (all zero bytes).</summary>
    public byte[] NewNameBuffer() => new byte[Math.Max(0, RecSize - 2) + 1];

    /// <summary>The name of the division <paramref name="ipos"/> read into <paramref name="buffer"/>: the bytes the file has, up to the first zero byte of the buffer; with <paramref name="trim"/> the blanks at the end are cut.</summary>
    public string DivisionName(uint ipos, byte[] buffer, bool trim)
    {
        int p = Pos(ipos) + 2;
        int n = p < 0 ? 0 : Math.Min(buffer.Length - 1, _data.Length - p);
        if (n > 0)
            Array.Copy(_data, p, buffer, 0, n);
        int length = Array.IndexOf(buffer, (byte)0);
        if (trim)
        {
            while (length > 0 && buffer[length - 1] == ' ')
                buffer[--length] = 0;
        }

        return Encoding.Latin1.GetString(buffer, 0, length);
    }
}

/// <summary>The static buffer the names of an index are read into (<c>textCdName</c> / <c>seqCdName</c> / <c>featCdName</c>): it is made anew when a longer name comes and lasts for the run of the program.</summary>
internal sealed class EmbossCdNameBuffer
{
    private byte[] _bytes = [];
    private int _longest;

    /// <summary><c>ajReadbinCharTrim</c>: the bytes of the field the file has over the start of the buffer, a zero byte behind the field, the blanks at the end of the text cut.</summary>
    public string Read(EmbossCdFile file, long pos, int size)
    {
        size = Math.Max(0, size);
        if (_longest < size || _bytes.Length == 0)
        {
            _longest = size;
            _bytes = new byte[size + 1];
        }

        file.Read(pos, _bytes, size);
        _bytes[size] = 0;
        int length = Array.IndexOf(_bytes, (byte)0);
        while (length > 0 && _bytes[length - 1] == ' ')
            _bytes[--length] = 0;
        return Encoding.Latin1.GetString(_bytes, 0, length);
    }

    /// <summary><c>name[length] = '\0'</c> of a search for a prefix.</summary>
    public void Cut(int length)
    {
        if (length >= 0 && length < _bytes.Length)
            _bytes[length] = 0;
    }
}

/// <summary>
/// The readers of the records of an index (<c>seqCdIdxName</c> / <c>seqCdIdxLine</c> / <c>seqCdTrgName</c> / <c>seqCdTrgLine</c> and the same of <c>ajtextdb.c</c> and <c>ajfeatdb.c</c>). They read into variables that stay between the records -
/// the static buffer of the names, the line of the index of entries and the line of the target file of the query - so what a file that is shorter than its header says does not have is what was read before.
/// </summary>
internal sealed class EmbossCdRecords(EmbossCdNameBuffer names)
{
    private readonly byte[] _ann = new byte[4], _sec = new byte[4], _div = new byte[2], _nhits = new byte[4], _first = new byte[4];

    public string IdxName(EmbossCdFile file, uint ipos) => names.Read(file, file.Pos(ipos), file.RecSize - 10);

    /// <summary>The name cut at the length of the prefix, in the buffer too.</summary>
    public string IdxName(EmbossCdFile file, uint ipos, int prefix) => Cut(IdxName(file, ipos), prefix);

    public (string Name, uint AnnOffset, uint SeqOffset, short DivCode) IdxLine(EmbossCdFile file, uint ipos)
    {
        string name = IdxName(file, ipos);
        long p = (long)file.Pos(ipos) + Math.Max(0, file.RecSize - 10);
        file.Read(p, _ann, 4);
        file.Read(p + 4, _sec, 4);
        file.Read(p + 8, _div, 2);
        return (name, BitConverter.ToUInt32(_ann), BitConverter.ToUInt32(_sec), BitConverter.ToInt16(_div));
    }

    // the number of hits and the first hit are read over before the name
    public string TrgName(EmbossCdFile file, uint ipos) => names.Read(file, (long)file.Pos(ipos) + 8, file.RecSize - 8);

    public string TrgName(EmbossCdFile file, uint ipos, int prefix) => Cut(TrgName(file, ipos), prefix);

    public (uint NHits, uint FirstHit, string Target) TrgLine(EmbossCdFile file, uint ipos)
    {
        long p = file.Pos(ipos);
        file.Read(p, _nhits, 4);
        file.Read(p + 4, _first, 4);
        return (BitConverter.ToUInt32(_nhits), BitConverter.ToUInt32(_first), TrgName(file, ipos));
    }

    private string Cut(string name, int prefix)
    {
        names.Cut(prefix);
        return name.Length > prefix ? name[..prefix] : name;
    }
}

/// <summary>
/// The database access method <c>emblcd</c> (<c>textAccessEmblcd</c> of <c>ajtextdb.c</c>): the EMBL CD-ROM index files of the <c>dbi</c> programs (<c>division.lkp</c>, <c>entrynam.idx</c>, and <c>FIELD.trg</c> / <c>FIELD.hit</c> for acnum, seqvn, taxon, keyword, des, gi)
/// are searched for the query and the entries are read from the database files at the offsets of the hits, one entry per hit. A5-8c3h, B09 F276.
/// </summary>
public static class EmbossCdAccess
{
    private const char Slash = '/';
    private static readonly string[] EmbossFields = ["id", "acc", "sv", "org", "key", "des", "gi"];
    private static readonly string?[] CdFields = [null, "acnum", "seqvn", "taxon", "keyword", "des", "gi"];

    private sealed class Index
    {
        public required EmbossCdFile Division, Entries;
        public required bool[] Skip;
        public required EmbossQuery Query;
        public required EmbossQueryEnv Env;
        public required EmbossCdRecords Records;
        public List<EmbossBtHit> Results = [];

        public EmbossCdFile? Open(string name)
        {
            string path = Query.IndexDir.Length == 0 ? name : $"{Query.IndexDir}{Slash}{name}";
            string? text = Env.Files(path);
            return text is null ? null : new EmbossCdFile(Encoding.Latin1.GetBytes(text));
        }

        public bool TrgOpen(string name, out EmbossCdFile? trg, out EmbossCdFile? hit)
        {
            hit = null;
            trg = Open(name + ".trg");
            if (trg is null)
                return false;
            hit = Open(name + ".hit");
            return hit is not null;
        }

        public void AddHit(uint ipos) => Add(Records.IdxLine(Entries, ipos));

        // the local variable the number of a hit is read into (j of textCdQryEntry, k of textCdTrgFind): a number the file does not have leaves that of the hit before, already lowered by one
        private readonly byte[] _hit = new byte[4];
        private bool _read;

        public void NewHitNumber() => _read = false;

        /// <summary>The hits of a target: <paramref name="count"/> numbers from the record <paramref name="first"/> (1 based) of the file of hits on, read one after the other.</summary>
        public void AddHits(EmbossCdFile hits, uint first, uint count)
        {
            long start = hits.Pos(unchecked(first - 1));
            for (uint j = 0; j < count; j++)
            {
                if (hits.Read(start + 4L * j, _hit, 4) < 4 && !_read)
                    throw new InvalidOperationException("The reference program reads memory it has not set: the file of hits ends before the first hit of a target.");
                _read = true;
                int number = unchecked(BitConverter.ToInt32(_hit) - 1);
                BitConverter.TryWriteBytes(_hit, number);
                AddHit(unchecked((uint)number));
            }
        }

        // a hit keeps the offset of the entry and the offset of its sequence (the two files of a gcg database)
        public void Add((string Name, uint AnnOffset, uint SeqOffset, short DivCode) line)
        {
            if (line.DivCode < 1 || line.DivCode > Skip.Length)
                throw new InvalidOperationException("The reference program reads memory it has not set: an index names a division that its division file does not have.");
            if (!Skip[line.DivCode - 1])
                Results.Add(new EmbossBtHit((uint)line.DivCode, line.AnnOffset) { Second = line.SeqOffset });
        }
    }

    /// <summary><c>textCdQryEntry</c> / <c>textCdQryQuery</c> (and <c>seqCdQryEntry</c> / <c>seqCdQryQuery</c>, which are the same searches): the hits of the query in an open index; <paramref name="skip"/> are the files that are left out.</summary>
    internal static IReadOnlyList<EmbossBtHit> Hits(EmbossQuery qry, EmbossQueryEnv env, EmbossCdFile division, EmbossCdFile entries, bool[] skip, EmbossCdNameBuffer names)
    {
        var ix = new Index { Division = division, Entries = entries, Skip = skip, Query = qry, Env = env, Records = new EmbossCdRecords(names) };
        _ = qry.QueryType == EmbossQueryType.Entry ? QryEntry(ix) : QryQuery(ix);
        if (qry.ResultsListLost && ix.Results.Count > 0)
            throw EmbossQuery.ResultsListAssertion(437);
        return ix.Results;
    }

    private static int CmpC(string a, string b) => string.CompareOrdinal(a, b);

    // textCdIdxSearch: the position of an entry name (binary search), -1 when there is none
    private static int IdxSearch(Index ix, string entry, out (string Name, uint AnnOffset, uint SeqOffset, short DivCode) line)
    {
        line = default;
        string key = entry.ToUpperInvariant();
        var fil = ix.Entries;
        if (fil.NRecords < 1)
            return -1;
        int ilo = 0, ihi = (int)fil.NRecords - 1, ipos = 0, icmp = 0;
        while (ilo <= ihi)
        {
            ipos = (ilo + ihi) / 2;
            icmp = CmpC(key, ix.Records.IdxName(fil, (uint)ipos));
            if (icmp == 0)
                break;
            if (icmp < 0)
                ihi = ipos - 1;
            else
                ilo = ipos + 1;
        }

        if (icmp != 0)
            return -1;
        line = ix.Records.IdxLine(fil, (uint)ipos);
        return ipos;
    }

    // textCdTrgSearch: the position of a target (the strange halving of the library), -1 when there is none or it has no hits
    private static int TrgSearch(Index ix, string entry, EmbossCdFile fp, out (uint NHits, uint FirstHit, string Target) line)
    {
        line = default;
        string key = entry.ToUpperInvariant();
        if (fp.NRecords < 1)
            return -1;
        int ilo = 0, ihi = (int)fp.NRecords;
        int ipos = (ilo + ihi) / 2;
        int icmp = CmpC(key, ix.Records.TrgName(fp, (uint)ipos));
        while (icmp != 0)
        {
            if (icmp < 0)
                ihi = ipos;
            else
                ilo = ipos;
            int itry = (ilo + ihi) / 2;
            if (itry == ipos)
                return -1;
            ipos = itry;
            icmp = CmpC(key, ix.Records.TrgName(fp, (uint)ipos));
        }

        line = ix.Records.TrgLine(fp, (uint)ipos);
        return line.NHits == 0 ? -1 : ipos;
    }

    private static string RemoveWild(string s)
    {
        int i = s.IndexOfAny(['?', '*']);
        return i >= 0 ? s[..i] : s;
    }

    // textCdIdxQuery: the entries whose name matches the wildcard
    private static void IdxQuery(Index ix, string idqry)
    {
        string idstr = idqry.ToUpperInvariant();
        string idpref = RemoveWild(idstr);
        var fil = ix.Entries;
        int jlo, ilo = jlo = 0;
        int jhi, ihi = jhi = (int)fil.NRecords - 1;
        int khi = jhi;
        int ilen = idpref.Length;
        int idlen = fil.RecSize - 10;
        if (idlen < ilen)
            ilen = idlen;
        bool first = true;
        if (ilen > 0)
        {
            while (ilo <= ihi)
            {
                int ipos = (ilo + ihi) / 2;
                string name = ix.Records.IdxName(fil, (uint)ipos, ilen);
                int icmp = CmpC(idpref, name);
                if (icmp == 0)
                {
                    if (first)
                    {
                        jhi = ihi;
                        first = false;
                        khi = ipos;
                    }

                    jlo = ipos;
                }

                if (icmp > 0)
                    ilo = ipos + 1;
                else
                    ihi = ipos - 1;
            }

            if (first)
                return;
            ilo = jlo + 1;
            ihi = jhi;
            while (ilo <= ihi)
            {
                int ipos = (ilo + ihi) / 2;
                string name = ix.Records.IdxName(fil, (uint)ipos, ilen);
                int icmp = CmpC(idpref, name);
                if (icmp == 0)
                    khi = ipos;
                if (icmp < 0)
                    ihi = ipos - 1;
                else
                    ilo = ipos + 1;
            }

            // the first and the last name are read again (for the debugging output of the library)
            ix.Records.IdxName(fil, (uint)jlo);
            ix.Records.IdxName(fil, (uint)khi);
        }

        for (int i = jlo; i < khi + 1; i++)
        {
            var line = ix.Records.IdxLine(fil, (uint)i);
            if (EmbossWild.Match(line.Name, idstr))
                ix.Add(line);
        }
    }

    // textCdTrgFind: the entries of the targets that match the wildcard
    private static int TrgFind(Index ix, string indexname, string queryName)
    {
        if (!ix.TrgOpen(indexname, out var trgfp, out var hitfp))
            return 0;
        string fdstr = queryName.ToUpperInvariant();
        string fdprefix = RemoveWild(fdstr);
        int b = 0, b2 = 0;
        int t = (int)trgfp!.NRecords - 1;
        int t2 = t, t3 = t;
        int prefixlen = fdprefix.Length;
        int trglen = trgfp.RecSize - 8;
        if (trglen < prefixlen)
            prefixlen = trglen;
        bool first = true;
        if (prefixlen > 0)
        {
            while (b <= t)
            {
                int pos = (t + b) / 2;
                string name = ix.Records.TrgName(trgfp, (uint)Math.Max(pos, 0), prefixlen);
                int cmp = CmpC(fdprefix, name);
                if (cmp == 0)
                {
                    if (first)
                    {
                        first = false;
                        t2 = t;
                        t3 = pos;
                    }

                    b2 = pos;
                }

                if (cmp > 0)
                    b = pos + 1;
                else
                    t = pos - 1;
            }

            if (first)
                return 0;
            b = b2 - 1;
            t = t2;
            while (b <= t)
            {
                int pos = (t + b) / 2;
                string name = ix.Records.TrgName(trgfp, (uint)Math.Max(pos, 0), prefixlen);
                int cmp = CmpC(fdprefix, name);
                if (cmp == 0)
                    t3 = pos;
                if (cmp < 0)
                    t = pos - 1;
                else
                    b = pos + 1;
            }

            ix.Records.TrgName(trgfp, (uint)b2);
            ix.Records.TrgName(trgfp, (uint)t3);
        }

        ix.NewHitNumber();
        int start = b2, end = t3;
        for (int i = start; i < end + 1; ++i)
        {
            string name = ix.Records.TrgName(trgfp, (uint)i);
            if (!EmbossWild.Match(name, fdstr))
                continue;
            var line = ix.Records.TrgLine(trgfp, (uint)i);
            ix.AddHits(hitfp!, line.FirstHit, line.NHits);
        }

        return ix.Results.Count;
    }

    // textCdTrgQuery
    private static void TrgQuery(Index ix, string field, string wildqry)
    {
        int ret = 0;
        if (field == "org")
            ret += TrgFind(ix, "taxon", wildqry);
        if (field == "key")
            ret += TrgFind(ix, "keyword", wildqry);
        if (field == "des")
            ret += TrgFind(ix, "des", wildqry);
        if (field == "sv")
            ret += TrgFind(ix, "seqvn", wildqry);
        if (field == "gi")
            ret += TrgFind(ix, "gi", wildqry);
        if (ix.Query.HasAcc && field == "acc")
            ret += TrgFind(ix, "acnum", wildqry);
        _ = ret;
    }

    // textCdQryEntry
    private static bool QryEntry(Index ix)
    {
        int ipos = -1;
        foreach (var fd in ix.Query.Fields)
        {
            if (fd.Link == 'E' && ix.Results.Count > 0)
                continue;
            int i = Array.IndexOf(EmbossFields, fd.Field);
            if (i >= 0)
            {
                if (CdFields[i] is null)
                {
                    ipos = IdxSearch(ix, fd.Wildquery, out var line);
                    if (ipos >= 0)
                        ix.Add(line);
                }
                else if (ix.TrgOpen(CdFields[i]!, out var trg, out var hit))
                {
                    int trghit = TrgSearch(ix, fd.Wildquery, trg!, out var tl);
                    if (trghit >= 0)
                    {
                        ipos = (int)tl.FirstHit;
                        ix.AddHits(hit!, tl.FirstHit, tl.NHits);
                    }
                }
            }
            else if (ix.TrgOpen(fd.Field, out var trg, out var hit))
            {
                int trghit = TrgSearch(ix, fd.Wildquery, trg!, out var tl);
                if (trghit >= 0)
                {
                    ipos = (int)tl.FirstHit;
                    ix.AddHits(hit!, tl.FirstHit, tl.NHits);
                }
            }
        }

        return ipos >= 0 && ix.Results.Count > 0;
    }

    // textCdQryQuery: the hits of every field combined with the link operators (the key of a hit is (file << 4) + offset), then sorted and made unique
    private static bool QryQuery(Index ix)
    {
        var table = new EmbossHitTable(100, true);
        ulong lasthits = 0;
        foreach (var field in ix.Query.Fields)
        {
            if (field.Link == 'E' && lasthits > 0)
                continue;
            ix.Results = [];
            if (field.Field == "id")
                IdxQuery(ix, field.Wildquery);
            else
                TrgQuery(ix, field.Field, field.Wildquery);
            ulong fdhits = (ulong)ix.Results.Count;
            switch (field.Link)
            {
                case 'I':
                case '|':
                    foreach (var h in ix.Results)
                        table.Put(h);
                    break;
                case '&':
                case '^':
                case 'E':
                case '!':
                    {
                        var nt = new EmbossHitTable(fdhits, true);
                        foreach (var h in ix.Results)
                            nt.Put(h);
                        if (field.Link == '&')
                            table.MergeAnd(nt);
                        else if (field.Link == '!')
                            table.MergeNot(nt);
                        else
                            table.MergeEor(nt);
                        break;
                    }
            }

            lasthits = fdhits;
        }

        // ajListSortUnique(textCdEntryCmp): by file then by offset, without duplicates
        var all = table.Values();
        var sorted = all.OrderBy(h => h.Dbno).ThenBy(h => h.Offset).ToList();
        ix.Results = [];
        EmbossBtHit? prev = null;
        foreach (var h in sorted)
        {
            if (prev is not null && prev.Dbno == h.Dbno && prev.Offset == h.Offset)
                continue;
            ix.Results.Add(h);
            prev = h;
        }

        return ix.Results.Count > 0;
    }

    /// <summary><c>textAccessEmblcd</c> for the whole query.</summary>
    public static EmbossQueryParse.ReadResult Access(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        var fail = new EmbossQueryParse.ReadResult(false, null, "", false);
        if (qry.IndexDir.Length == 0)
        {
            context.Error(qry.QueryType == EmbossQueryType.All ? $"no indexdir defined for database {qry.DbName}" : $"no indexdir defined for database '{qry.DbName}'");
            if (qry.QueryType != EmbossQueryType.All)
                context.Warn($"Failed to open index for database '{qry.DbName}'");
            return fail;
        }

        string Path(string name) => qry.IndexDir.Length == 0 ? name : $"{qry.IndexDir}{Slash}{name}";
        string? divText = env.Files(Path("division.lkp"));
        if (divText is null)
        {
            context.Warn($"Cannot open division file in '{qry.IndexDir}' for database '{qry.DbName}'");
            if (qry.QueryType != EmbossQueryType.All)
                context.Warn($"Failed to open index for database '{qry.DbName}'");
            return fail;
        }

        var division = new EmbossCdFile(Encoding.Latin1.GetBytes(divText));
        if (qry.QueryType == EmbossQueryType.All)
        {
            // textCdAll: every file of the database that is included, read one after the other
            var files = new List<string?>();
            foreach (string name in division.DivisionNames())
            {
                string full = FullName(name, qry.Directory);
                if (EmbossIndexAccess.Included(full, qry.Exclude, qry.Filename))
                    files.Add(env.Files(full));
            }

            var list = EmbossQueryParse.ReadResult.OfList(files, qry.Filename, qry.DbName);
            if (list.Ok)
                qry.QryDone = !qry.CaseId;
            return list;
        }

        var skip = new bool[Math.Max(1, (int)division.NRecords)];
        uint record = 0;
        foreach (string name in division.DivisionNames())
        {
            if (!EmbossIndexAccess.Included(FullName(name, qry.Directory), qry.Exclude, qry.Filename))
                skip[record] = true;
            record++;
        }

        string? entText = env.Files(Path("entrynam.idx"));
        if (entText is null)
        {
            context.Error($"Cannot open index file '{Path("entrynam.idx")}' for database '{qry.DbName}'");
            context.Warn($"Failed to open index for database '{qry.DbName}'");
            return fail;
        }

        // textCdQryQuery: the query is done as soon as the index is open, whatever it answers
        if (qry.QueryType != EmbossQueryType.Entry)
            qry.QryDone = !qry.CaseId;
        var results = Hits(qry, env, division, new EmbossCdFile(Encoding.Latin1.GetBytes(entText)), skip, env.TextCdName);
        if (results.Count == 0)
            return fail;

        // textCdQryNext for every hit: the data file of the division is opened when it changes (a file that is missing ends the read)
        var hitTexts = new List<string>();
        bool fault = false;
        string? current = null;
        uint currentDiv = 0;
        var nameBuffer = division.NewNameBuffer();
        foreach (var h in results)
        {
            if (h.Dbno != currentDiv)
            {
                currentDiv = h.Dbno;
                string name = division.DivisionName(h.Dbno - 1, nameBuffer, false);
                int blank = name.IndexOf(' ', StringComparison.Ordinal);
                string datfile = blank >= 0 ? name[..blank] : name;
                if (datfile.Length == 0)
                {
                    context.Error($"index division file error '{name}'");
                    break;
                }

                string full = datfile.Contains('/', StringComparison.Ordinal) || qry.Directory.Length == 0 ? datfile : qry.Directory.TrimEnd('/') + "/" + datfile;
                current = env.Files(full);
                if (current is null)
                {
                    // after an earlier hit the file of that one has been closed and the buffer of the input still reads it (its message comes when the reading gets there, which is the fault)
                    fault = hitTexts.Count > 0;
                    if (!fault)
                        context.Error($"Cannot open file '{datfile}' for database '{qry.DbName}'");
                    break;
                }
            }

            hitTexts.Add(h.Offset < (ulong)current!.Length ? current[(int)h.Offset..] : "");
        }

        if (hitTexts.Count == 0)
            return fail;
        qry.QryDone = !qry.CaseId;
        return new EmbossQueryParse.ReadResult(true, hitTexts[0], qry.Filename, false, qry.DbName) { HitTexts = hitTexts, HitFault = fault };
    }

    // ajFilenameReplacePathS: a name of the division file without a path is a file of the directory of the database
    private static string FullName(string name, string directory) =>
        name.Contains('/', StringComparison.Ordinal) || directory.Length == 0 ? name : directory.TrimEnd('/') + "/" + name;
}
