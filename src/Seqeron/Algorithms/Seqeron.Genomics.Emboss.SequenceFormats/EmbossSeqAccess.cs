// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S107, S3776, S1121, S3358, S1066, S1854, S2325, S3923

using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Infrastructure;

/// <summary>
/// The sequence access methods of <c>ajseqdb.c</c> that read local binary databases: <c>gcg</c> (<c>seqAccessGcg</c>: the <c>.ref</c> / <c>.seq</c> files of a GCG database indexed by <c>dbigcg</c>), <c>embossgcg</c>
/// (<c>seqAccessEmbossGcg</c>: the same files indexed by <c>dbxgcg</c>) and <c>blast</c> (<c>seqAccessBlast</c>: the header, sequence and table files of a BLAST database of the old layout indexed by <c>dbiblast</c>).
/// Every entry is read by a call of its own (<c>textin-&gt;Single</c>): the lines of the entry go to the buffer of the input and the sequence to <c>seqin-&gt;Inseq</c>. B09 WP113f.
/// </summary>
internal static partial class EmbossSeqAccess
{
    private const string Source = "ajseqdb.c";

    // ajFatal: the library stops with the line of its source
    private static EmbossFatalException Fatal(int line, string message, string source = Source) => new($"\n   EMBOSS An error in {source} at line {line}:\n{message}");

    // a run on which the reference program dies by a fault or reads memory it has not set
    private static InvalidOperationException Fault(string what) => new($"The reference program dies by a fault (or reads memory it has not set): {what}.");

    private static EmbossQueryParse.ReadResult Failed() => new(false, null, "", false);

    // ajFileNewInNamePathS: the name after the path ("./" when there is none)
    private static string Join(string directory, string name) => directory.Length == 0 ? name : directory.EndsWith('/') ? directory + name : directory + "/" + name;

    // the name of an open file as the messages print it
    private static string Printed(string directory, string name) => Join(directory.Length == 0 ? "./" : directory, name);

    // ajFilenameReplacePathS: the directory of the database replaces the one of a name
    private static string ReplacePath(string name, string directory) => directory.Length == 0 ? name : Join(directory, name[(name.LastIndexOf('/') + 1)..]);

    /// <summary>A file of a database that is open: its bytes (latin-1) and the position in it.</summary>
    private sealed class Reader(string text, string printed)
    {
        public long Position;

        public string Name => printed;

        public long Length => text.Length;

        // ajReadline: the line with its end (one is added when the file has none); a zero byte ends the text of its line (fgets); null at the end of the file
        public string? Line()
        {
            if (Position >= text.Length || Position < 0)
                return null;
            int p = (int)Position;
            int e = text.IndexOf('\n', p);
            int end = e < 0 ? text.Length : e + 1;
            Position = end;
            string line = text[p..end];
            int nul = line.IndexOf('\0', StringComparison.Ordinal);
            if (nul >= 0)
                line = line[..nul];
            return line.EndsWith('\n') ? line : line + "\n";
        }

        // fread of up to count bytes: as many as the file holds from the position
        public string Read(long count)
        {
            if (Position >= text.Length || Position < 0 || count <= 0)
                return "";
            int n = (int)Math.Min(count, text.Length - Position);
            string r = text.Substring((int)Position, n);
            Position += n;
            return r;
        }

        // ajReadbinIntEndian: a big-endian integer of four bytes
        public int Int()
        {
            string b = Read(4);
            if (b.Length < 4)
                throw Fault($"the file '{printed}' ends inside a number of its tables");
            return (b[0] << 24) | (b[1] << 16) | (b[2] << 8) | b[3];
        }
    }

    private static Reader? Open(EmbossQueryEnv env, string directory, string name)
    {
        string? text = env.Files(Join(directory, name));
        return text is null ? null : new Reader(text, Printed(directory, name));
    }

    // ---------------------------------------------------------------------------------------------------------------- the CD-ROM index (seqCdQryOpen / Entry / Query)

    private sealed class CdState
    {
        private byte[]? _name;

        // qryd->name: one buffer for every division that is read
        public string DivisionName(int div, bool trim) => Division.DivisionName((uint)(div - 1), _name ??= Division.NewNameBuffer(), trim);

        public required EmbossCdFile Division;
        public required bool[] Skip;
        public EmbossCdFile? Entries;
    }

    // seqCdQryOpen: the division file (the files that filename / exclude leave out are skipped) and the index of entries
    private static CdState? CdOpen(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        if (qry.IndexDir.Length == 0)
        {
            context.Error($"no indexdir defined for database '{qry.DbName}'");
            return null;
        }

        string? divText = env.Files(Join(qry.IndexDir, "division.lkp"));
        if (divText is null)
        {
            context.Warn($"Cannot open division file '<null>' for database '{qry.DbName}'");
            return null;
        }

        var division = new EmbossCdFile(Encoding.Latin1.GetBytes(divText));
        var skip = new bool[Math.Max(1, (int)division.NRecords)];
        uint record = 0;
        foreach (string name in division.DivisionNames())
        {
            if (!EmbossIndexAccess.Included(ReplacePath(name, qry.Directory), qry.Exclude, qry.Filename))
                skip[record] = true;
            record++;
        }

        string? entries = env.Files(Join(qry.IndexDir, "entrynam.idx"));
        if (entries is null)
        {
            context.Error($"Cannot open index file '<null>' for database '{qry.DbName}'");
            return null;
        }

        return new CdState { Division = division, Skip = skip, Entries = new EmbossCdFile(Encoding.Latin1.GetBytes(entries)) };
    }

    // seqCdQryEntry / seqCdQryQuery: the hits of the query
    private static Queue<EmbossBtHit> CdHits(EmbossQuery qry, EmbossQueryEnv env, CdState state)
    {
        if (qry.QueryType != EmbossQueryType.Entry)
            qry.QryDone = !qry.CaseId;
        var hits = EmbossCdAccess.Hits(qry, env, state.Division, state.Entries!, state.Skip, qry.DataType == "features" ? env.FeatCdName : env.SeqCdName);
        if (qry.QueryType == EmbossQueryType.Entry && hits.Count > 0 && !qry.CaseId)
            qry.QryDone = true;
        return new Queue<EmbossBtHit>(hits);
    }

    // seqCdDivNext: the next file that is included (1 based), 0 when there is none
    private static int DivisionNext(CdState state, int div)
    {
        for (int i = div; i < state.Division.NRecords; i++)
        {
            if (!state.Skip[i])
                return i + 1;
        }

        return 0;
    }

    private static readonly Regex RegDivision = new("^([^ ]+)( +([^ ]+))?", RegexOptions.CultureInvariant);

    // ---------------------------------------------------------------------------------------------------------------- gcg

    // the lines of the ajFatal calls of the readers of an entry: of the sequence methods (ajseqdb.c) and of the feature methods (ajfeatdb.c), for gcg and for embossgcg
    private sealed record GcgLines(int RefStart, int RefId, int SeqId, int Read, int Type, int AfterRead, int PartRead, int PartType, int AfterPart);

    private static readonly GcgLines SeqGcgLines = new(3841, 3866, 4024, 4064, 4077, 4082, 4113, 4126, 4131),
        SeqDbxLines = new(2534, 2560, 2718, 2758, 2771, 2776, 2807, 2820, 2825),
        FeatGcgLines = new(1531, 1556, 1712, 1752, 1765, 1770, 1802, 1815, 1820),
        FeatDbxLines = new(2752, 2778, 2935, 2975, 2988, 2993, 3024, 3037, 3042);

    private sealed class Gcg
    {
        public required EmbossQuery Query;
        public required EmbossQueryEnv Env;
        public required EmbossFeatureReadContext Context;
        public CdState? Cd;
        public int Div;
        public Reader? Ref, Seq;
        public string? Inseq;
        public bool Dbx;

        // the feature methods (ajfeatdb.c) read the entry as the sequence methods do, under their own names and lines
        public bool Features => Query.DataType == "features";
        private GcgLines At => (Features, Dbx) switch { (false, false) => SeqGcgLines, (false, true) => SeqDbxLines, (true, false) => FeatGcgLines, _ => FeatDbxLines };
        public string Method => Features ? "feat" : "seq";

        private EmbossFatalException Stop(int line, string message) => Fatal(line, message, Features ? "ajfeatdb.c" : Source);

        // seqCdQryFile: the reference file and the sequence file of a division ("ref seq")
        public bool CdFile()
        {
            string name = Cd!.DivisionName(Div, false);
            var m = RegDivision.Match(name);
            if (!m.Success)
            {
                Context.Error($"index division file error '{name}'");
                return false;
            }

            string datfile = m.Groups[1].Value, seqfile = m.Groups[3].Value;
            Ref = Open(Env, Query.Directory, datfile);
            if (Ref is null)
            {
                Context.Error($"Cannot open database file '{datfile}' for database '{Query.DbName}'");
                return false;
            }

            if (seqfile.Length == 0)
                throw Fault("the division of a gcg database names no sequence file");
            Seq = Open(Env, Query.Directory, seqfile);
            if (Seq is null)
            {
                Context.Error($"Cannot open sequence file '{seqfile}' for database '{Query.DbName}'");
                return false;
            }

            return true;
        }

        // seqGcgLoadBuff / seqEmbossGcgLoadBuff: the annotation to the buffer, the sequence to Inseq; the files are closed when the reference file is at its end
        public List<string> Load()
        {
            var buffer = new List<string>();
            ReadRef(buffer);
            ReadSeq(buffer);
            if (Ref is null)
                Seq = null;
            return buffer;
        }

        private static readonly Regex RegRefId = new("^>...([^ \n]+)", RegexOptions.CultureInvariant);
        private static readonly Regex RegSplit = new(@"_0+\z", RegexOptions.CultureInvariant);
        private static readonly Regex RegId = new(@"^>...([^ ]+) +([^ ]+) +(Dummy Header|[^ ]+) +([^ ]+) +([0-9]+)", RegexOptions.CultureInvariant);
        private static readonly Regex RegIdDbx = new(@"^>...([^ ]+) +(Dummy Header|[^ ]+) +([^ ]+) +([^ ]+) +([0-9]+)", RegexOptions.CultureInvariant);
        private static readonly Regex RegIdPir = new("^>[PF]1;([^ ]+)", RegexOptions.CultureInvariant);
        private static readonly Regex RegCont = new("^([^ ]+) +([^ ]+) +([^ ]+) +([^ ]+) +([^ ]+) +([^ ]+) +([^ ]+) +([^ ]+) +([0-9]+)", RegexOptions.CultureInvariant);

        // the id of a split entry: the text up to its last '_'
        private static string SplitPrefix(string id) => id[..(id.LastIndexOf('_') + 1)];

        // seqGcgReadRef / seqEmbossGcgReadRef
        private void ReadRef(List<string> buffer)
        {
            var libr = Ref ?? throw Fault("a closed reference file is read");
            string? line = libr.Line();
            if (line is null)
                return;
            if (line[0] != '>')
                throw Stop(At.RefStart, $"{Method}GcgReadRef bad entry start:\n'{line}'");
            bool pir = line.Length > 3 && line[3] == ';';
            if (pir)
                buffer.Add(line);
            var m = RegRefId.Match(line);
            if (!m.Success)
                throw Stop(At.RefId, $"{Method}{(Dbx ? "EmbossGcg" : "Gcg")}ReadRef bad ID line\n'{line}'\n");
            string id = m.Groups[1].Value;
            bool continued = RegSplit.IsMatch(id), skipping = false;
            if (continued)
                id = SplitPrefix(id);
            line = libr.Line();                                             // the description line
            if (line is null)
                return;
            if (pir)
                buffer.Add(line);
            long position = libr.Position;
            while ((line = libr.Line()) is not null)
            {
                if (line[0] == '>')
                {
                    bool more = false;
                    if (continued)
                    {
                        skipping = true;
                        var next = RegRefId.Match(line);
                        more = next.Success && next.Groups[1].Value.StartsWith(id, StringComparison.Ordinal);
                    }

                    if (!more)
                    {
                        libr.Position = position;
                        return;
                    }
                }

                position = libr.Position;
                if (!skipping)
                    buffer.Add(line.Replace(". .", "..", StringComparison.Ordinal));
            }

            Ref = null;
        }

        // one block of a sequence: the residues of an entry (or of a part of a split entry) in the coding of its type. The feature methods read the block and drop it: a short block of characters is not seen there
        private string Block(Reader libs, int length, string type, string entry, bool first)
        {
            long block = type.StartsWith('2') ? ((long)length + 3) / 4 : length;
            string bytes = libs.Read(block);
            if (bytes.Length == 0)
                throw Stop(first ? At.Read : At.PartRead, $"error reading file {libs.Name}");
            if (bytes.Length < block && !(Features && type.StartsWith('A')))
                throw Fault($"the sequence of the entry '{entry}' is shorter than its header says");
            if (type.StartsWith('2'))
                return Decode(bytes, length);
            if (type.StartsWith('A'))
                return bytes;
            throw first ? Stop(At.Type, $"Unknown GCG entry type '{type}', entry name '{entry}'") : Stop(At.PartType, $"Unknown GCG entry: name '{entry}'");
        }

        // seqGcgBinDecode: two bits for a base, the high bits of a byte first
        private static string Decode(string bytes, int length)
        {
            const string bases = "CTAG";
            var r = new char[bytes.Length * 4];
            for (int i = 0; i < bytes.Length; i++)
            {
                int b = bytes[i];
                r[4 * i] = bases[(b >> 6) & 3];
                r[4 * i + 1] = bases[(b >> 4) & 3];
                r[4 * i + 2] = bases[(b >> 2) & 3];
                r[4 * i + 3] = bases[b & 3];
            }

            return new string(r, 0, length);
        }

        private static int Length(string digits) =>
            int.TryParse(digits, NumberStyles.None, CultureInfo.InvariantCulture, out int n) && n < 1 << 28 ? n : throw Fault($"the length '{digits}' of a GCG entry does not fit");

        // seqGcgReadSeq / seqEmbossGcgReadSeq
        private void ReadSeq(List<string> buffer)
        {
            var libs = Seq ?? throw Fault("a closed sequence file is read");
            string? line = libs.Line();
            if (line is null)
                return;
            var header = Dbx ? RegIdDbx : RegId;
            var m = header.Match(line);
            string type, id = "";
            int length = 0;
            bool pir = false, continued = false;
            if (m.Success)
            {
                type = m.Groups[3].Value;
                id = m.Groups[1].Value;
                length = Length(m.Groups[5].Value);
                continued = RegSplit.IsMatch(id);
                if (continued)
                    id = SplitPrefix(id);
            }
            else if (RegIdPir.IsMatch(line))
            {
                type = "ASCII";
                pir = true;
            }
            else
            {
                throw Stop(At.SeqId, $"{Method}{(Dbx ? "EmbossGcg" : "Gcg")}ReadSeq bad ID line\n'{line}'\n");
            }

            if (libs.Line() is null)                                        // the description line
                return;
            if (pir)
            {
                long position = libs.Position;
                while ((line = libs.Line()) is not null)
                {
                    if (line[0] == '>')
                    {
                        libs.Position = position;
                        break;
                    }

                    position = libs.Position;
                    buffer.Add(line);
                }

                return;
            }

            var sequence = new StringBuilder(Block(libs, length, type, m.Groups[1].Value, true));
            if (libs.Line() is null)
                throw Stop(At.AfterRead, $"error reading file {libs.Name}");
            if (continued)
            {
                long position = libs.Position;
                while ((line = libs.Line()) is not null)
                {
                    // a line that is no header matches nothing: the captured texts are empty and are no prefix of the identifier
                    var part = header.Match(line);
                    if (!part.Success || !part.Groups[1].Value.StartsWith(id, StringComparison.Ordinal))
                    {
                        libs.Position = position;
                        break;
                    }

                    length = Length(part.Groups[5].Value);
                    string? description = libs.Line();
                    if (description is null)
                    {
                        Inseq = sequence.ToString();
                        return;
                    }

                    string block = Block(libs, length, type, part.Groups[1].Value, false);
                    if (libs.Line() is null)
                        throw Stop(At.AfterPart, $"error reading file {libs.Name}");
                    position = libs.Position;
                    if (Features)
                        continue;                                             // featGcgReadSeq reads the position of the part and does not use it: no sequence is made
                    var from = RegCont.Match(description);
                    int start = from.Success ? Length(from.Groups[9].Value) : 0;
                    if (start < 1 || start - 1 > sequence.Length)
                        throw Fault("the position of a part of a split entry is not one inside the parts read before it");
                    sequence.Length = start - 1;
                    sequence.Append(block);
                }
            }

            if (!Features)
                Inseq = sequence.ToString();
        }

        // the database name is set by a search only: seqGcgAll and seqEmbossGcgAll leave it empty, and no file name is set either (the attribute filename only chooses the files)
        public EmbossQueryParse.ReadResult Result(List<string> buffer, Func<EmbossQueryParse.ReadResult> next) =>
            new(true, "", Query.QueryType == EmbossQueryType.All ? "" : Query.Filename, false, Query.QueryType == EmbossQueryType.All ? null : Query.DbName) { Lines = buffer, LastLine = buffer.Count > 0 ? buffer[^1] : "", Inseq = Inseq, Next = next, Nofile = Features };
    }

    /// <summary><c>seqAccessGcg</c>.</summary>
    public static EmbossQueryParse.ReadResult GcgAccess(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        var gcg = new Gcg { Query = qry, Env = env, Context = context };
        gcg.Cd = CdOpen(qry, env, context);
        if (qry.QueryType == EmbossQueryType.All)
        {
            if (gcg.Cd is null)
            {
                context.Error($"{gcg.Method}GcgAll failed");
                return Failed();
            }

            return GcgAll(gcg);
        }

        if (gcg.Cd is null)
        {
            context.Warn($"Failed to open index for database '{qry.DbName}'");
            return Failed();
        }

        var hits = CdHits(qry, env, gcg.Cd);
        return GcgNext(gcg, hits);
    }

    // seqAccessGcg: the next hit
    private static EmbossQueryParse.ReadResult GcgNext(Gcg gcg, Queue<EmbossBtHit> hits)
    {
        if (hits.Count == 0)
            return Failed();
        var hit = hits.Dequeue();
        if (hit.Dbno != gcg.Div)
        {
            gcg.Div = (int)hit.Dbno;
            if (!gcg.CdFile())
                return Failed();
        }
        else if (gcg.Ref is null)
        {
            throw Fault("a further entry of a file whose last entry has been read is looked for in the closed file");
        }

        gcg.Ref!.Position = (long)hit.Offset;
        if (gcg.Seq is not null)
            gcg.Seq.Position = (long)hit.Second;
        if (!gcg.Query.CaseId)
            gcg.Query.QryDone = true;
        var buffer = gcg.Load();
        // featAccessGcg keeps its buffer from hit to hit; featAccessEmbossGcg and the "all" methods start a new (or cleared) one
        return gcg.Result(buffer, () => GcgNext(gcg, hits)) with { Appends = gcg.Features };
    }

    // seqGcgAll: every entry of every file that is included
    private static EmbossQueryParse.ReadResult GcgAll(Gcg gcg)
    {
        if (gcg.Ref is null)
        {
            gcg.Div = DivisionNext(gcg.Cd!, gcg.Div);
            if (gcg.Div == 0)
                return Failed();
            if (!gcg.CdFile())
            {
                gcg.Context.Error($"{gcg.Method}GcgAll out of data");
                return Failed();
            }
        }

        var buffer = gcg.Load();
        if (!gcg.Query.CaseId)
            gcg.Query.QryDone = true;
        return gcg.Result(buffer, () => GcgAll(gcg));
    }

    // ---------------------------------------------------------------------------------------------------------------- embossgcg

    private sealed class Dbx
    {
        public required Gcg Entry;
        public required List<string> Files;
        public List<string>? References;
        public bool[]? Skip;
        public int Div = -1;
    }

    /// <summary><c>seqAccessEmbossGcg</c>.</summary>
    public static EmbossQueryParse.ReadResult EmbossGcgAccess(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        string alias = qry.DbAlias.Length > 0 ? qry.DbAlias : qry.DbName;
        var entry = new Gcg { Query = qry, Env = env, Context = context, Dbx = true };
        if (qry.QueryType == EmbossQueryType.All)
        {
            var (all, references) = EmbossIndexAccess.ReadEntriesAndReferences(alias, qry.IndexDir, qry.Directory, env.Files);
            return DbxAll(new Dbx { Entry = entry, Files = all, References = references }, -1);
        }

        var found = EmbossIndexAccess.SequenceHits(qry, env, context, alias);
        if (found is null)
            return Failed();
        var (files, refs, hits) = found.Value;
        if (hits.Count == 0)
        {
            qry.ResultsListLost = true;                           // seqEmbossQryClose frees the list
            return Failed();
        }

        var dbx = new Dbx { Entry = entry, Files = files, References = refs };
        if (qry.Exclude.Length > 0)
            dbx.Skip = [.. files.Select(f => !EmbossIndexAccess.Included(f, qry.Exclude, qry.Filename))];
        return DbxNext(dbx, new Queue<EmbossBtHit>(hits));
    }

    // ajFileNewInNameS of a file of the .ent list (the directory is in the name)
    private static Reader? Listed(EmbossQueryEnv env, string name)
    {
        string? text = env.Files(name);
        return text is null ? null : new Reader(text, name);
    }

    private static string FileAt(List<string> files, long i) => i >= 0 && i < files.Count ? files[(int)i] : throw Fault("an index names a file that its list of files does not have");

    // seqEmbossQryNext and seqEmbossGcgLoadBuff
    private static EmbossQueryParse.ReadResult DbxNext(Dbx dbx, Queue<EmbossBtHit> hits)
    {
        var gcg = dbx.Entry;
        EmbossBtHit? hit = null;
        while (hits.Count > 0 && hit is null)
        {
            var h = hits.Dequeue();
            if (dbx.Skip is null || h.Dbno >= dbx.Skip.Length || !dbx.Skip[h.Dbno])
                hit = h;
        }

        if (hits.Count == 0)
            gcg.Query.ResultsListLost = true;                     // seqEmbossQryClose after the last hit
        if (hit is null)
            return Failed();
        if (hit.Dbno != dbx.Div)
        {
            dbx.Div = (int)hit.Dbno;
            gcg.Seq = null;
            if (dbx.References is not null)
                gcg.Ref = null;
        }

        gcg.Seq ??= Listed(gcg.Env, FileAt(dbx.Files, hit.Dbno));
        if (gcg.Seq is null)
            return Failed();
        if (dbx.References is null)
            throw Fault("the index of an embossgcg database has no reference files");
        gcg.Ref ??= Listed(gcg.Env, FileAt(dbx.References, hit.Dbno));
        if (gcg.Ref is null)
            return Failed();
        gcg.Seq.Position = (long)hit.Offset;
        gcg.Ref.Position = (long)hit.Second;
        if (!gcg.Query.CaseId)
            gcg.Query.QryDone = true;
        var buffer = gcg.Load();
        return gcg.Result(buffer, () => DbxNext(dbx, hits));
    }

    // seqEmbossGcgAll: the files of the list that are included, one after the other
    private static EmbossQueryParse.ReadResult DbxAll(Dbx dbx, int i)
    {
        var gcg = dbx.Entry;
        if (gcg.Seq is null)
        {
            bool ok = false;
            while (!ok && ++i < dbx.Files.Count)
                ok = EmbossIndexAccess.Included(dbx.Files[i], gcg.Query.Exclude, gcg.Query.Filename);
            if (i >= dbx.Files.Count)
                return Failed();
            gcg.Seq = Listed(gcg.Env, dbx.Files[i]);
            if (gcg.Seq is null)
                return Failed();
            if (dbx.References is not null)
                gcg.Ref = Listed(gcg.Env, FileAt(dbx.References, i));
            if (gcg.Ref is null)
                return Failed();
        }

        var buffer = gcg.Load();
        if (!gcg.Query.CaseId)
            gcg.Query.QryDone = true;
        int at = i;
        return gcg.Result(buffer, () => DbxAll(dbx, at));
    }

    // ---------------------------------------------------------------------------------------------------------------- blast

    private const string BlastBases = "ACGT", BlastAmbiguity = "NACMGRSVTWYHKDBN", BlastProtein1 = "-ARNDCQEGHILKMFPSTWYVBZX*", BlastProtein2 = "-ABCDEFGHIKLMNPQRSTVWXYZ*";

    private static readonly string[] BlastSequence = ["bsq", "csq", "psq", "nsq"], BlastHeader = ["ahd", "nhd", "phr", "nhr"], BlastTable = ["atb", "ntb", "pin", "nin"];

    private sealed class Blast
    {
        public required EmbossQuery Query;
        public required EmbossQueryEnv Env;
        public required EmbossFeatureReadContext Context;
        public CdState? Cd;
        public int Div;
        public long Number;                                   // qryd->idnum: the entry of the division
        private int _type;                                    // 0 protein (BLAST 1), 1 nucleotide (BLAST 1), 2 protein (BLAST 2), 3 nucleotide (BLAST 2)
        private long _size, _topCompressed, _topSource, _topHeader, _topAmbiguity;
        private Reader? _sequences, _headers, _table, _source;
        private string? _inseq;

        public bool HasHeaders => _headers is not null;

        // seqBlastOpen: the files of the division (of the next file that is included, with next) and the head of its table file
        public bool Open(bool next)
        {
            if (next)
            {
                Div = DivisionNext(Cd!, Div);
                if (Div == 0)
                    return false;
            }

            string name = Cd!.DivisionName(Div, true);
            _type = 0;                                            // reset before the name of the division is read
            var m = RegDivision.Match(name);
            if (!m.Success)
            {
                Context.Warn($"index division file error '{name}'");
                return false;
            }

            string datfile = m.Groups[1].Value;
            bool blast2 = !datfile.EndsWith('b');
            bool dna = string.Equals(Query.DbType, "N", StringComparison.OrdinalIgnoreCase);
            _type = (blast2 ? 2 : 0) + (dna ? 1 : 0);
            int dot = datfile.LastIndexOf('.');
            string source = dot > datfile.LastIndexOf('/') ? datfile[..dot] : datfile;
            _sequences = EmbossSeqAccess.Open(Env, Query.Directory, source + "." + BlastSequence[_type]);
            _headers = EmbossSeqAccess.Open(Env, Query.Directory, source + "." + BlastHeader[_type]);
            _table = EmbossSeqAccess.Open(Env, Query.Directory, source + "." + BlastTable[_type]);
            _source = EmbossSeqAccess.Open(Env, Query.Directory, source);
            ReadHead(blast2, dna);
            return true;
        }

        private void ReadHead(bool blast2, bool dna)
        {
            var table = _table ?? throw Fault("the table file of a BLAST database cannot be opened");
            table.Int();                                          // database type
            table.Int();                                          // format
            long header = 8;
            int titleLength = table.Int();
            if (titleLength < 0 || titleLength > table.Length || (!blast2 && titleLength == 0))
                throw Fault($"the title of the table file '{table.Name}' does not have a length it can have");
            int padded = blast2 ? titleLength : (titleLength + 3) / 4 * 4;
            if (padded > 0 && table.Read(padded).Length == 0)
                throw Fatal(4545, $"error reading file {table.Name}");
            header += 4 + padded;
            if (blast2)
            {
                int dateLength = table.Int();
                if (dateLength < 0 || dateLength > table.Length)
                    throw Fault($"the date of the table file '{table.Name}' does not have a length it can have");
                if (table.Read(dateLength).Length == 0)
                    throw Fatal(4570, $"error reading file {table.Name}");
                header += 4 + dateLength;
            }

            if (dna && !blast2)
            {
                table.Int();                                      // length of the source lines
                header += 4;
            }

            _size = table.Int();
            table.Int();                                          // the total and the longest length, in an order that depends on the type
            table.Int();
            header += 12;
            long clean = 0;
            if (dna && !blast2)
            {
                table.Int();                                      // compressed length
                clean = table.Int();
                header += 8;
            }

            _topSource = _topAmbiguity = 0;
            if (blast2)
            {
                _topHeader = header;
                _topCompressed = _topHeader + (_size + 1) * 4;
                if (dna)
                    _topAmbiguity = _topCompressed + (_size + 1) * 4;
            }
            else
            {
                _topCompressed = header + clean * 4;
                if (dna)
                {
                    _topSource = _topCompressed + (_size + 1) * 4;
                    _topHeader = _topSource + (_size + 1) * 4;
                    _topAmbiguity = _topHeader + (_size + 1) * 4;
                }
                else
                {
                    _topHeader = _topCompressed + (_size + 1) * 4;
                }
            }
        }

        private (long Start, long End) Pair(long top)
        {
            var table = _table!;
            table.Position = top + 4 * Number;
            return (table.Int(), table.Int());
        }

        private static Reader Needed(Reader? file, string what, long position)
        {
            if (file is null)
                throw Fault($"the {what} file of a BLAST database cannot be opened");
            if (position < 0)
                throw Fault($"the table of a BLAST database names a position before the start of the {what} file");
            file.Position = position;
            return file;
        }

        private static string Exactly(Reader file, long count)
        {
            string r = file.Read(count);
            return r.Length == count ? r : throw Fault($"the file '{file.Name}' of a BLAST database is shorter than its table says");
        }

        // seqBlastReadTable: the header of the entry to the buffer, its sequence to Inseq; false when there is no entry or its sequence cannot be read
        public bool ReadEntry(List<string> buffer)
        {
            if (Number >= _size)
                return false;
            if (Number < 0)
                throw Fault("an index names the entry before the first one of a BLAST database");
            var (start, end) = Pair(_topHeader);
            long length = end != 0 ? end - start : _size - start;
            if (length < 0)
                throw Fault("the table of a BLAST database gives a header a negative length");
            var headers = Needed(_headers, "header", start);
            string header = headers.Read(length);
            if (header.Length == 0)
                throw Fatal(6579, $"error reading file {headers.Name}");
            if (header.Length < length)
                throw Fault($"the file '{headers.Name}' of a BLAST database is shorter than its table says");
            buffer.Clear();
            buffer.Add(_type >= 2 ? ">" + header : header);
            (start, end) = Pair(_topCompressed);
            long sourceStart = 0, sourceEnd = 0, ambiguities = 0;
            if (_type == 1 && _source is not null)
                (sourceStart, sourceEnd) = Pair(_topSource);
            if (_type == 3)
            {
                _table!.Position = _topAmbiguity + 4 * Number;
                ambiguities = _table.Int();
            }

            string? sequence = _type switch
            {
                0 or 2 => Protein(start, end, _type == 2 ? BlastProtein2 : BlastProtein1),
                3 => Nucleotide2(start, end, ambiguities),
                _ => _source is not null ? FromSource(sourceStart, sourceEnd) : Nucleotide1(start, end),
            };
            if (sequence is null)
                return false;
            _inseq = sequence;
            return true;
        }

        private static int Byte(Reader file)
        {
            string b = file.Read(1);
            return b.Length == 1 ? b[0] : throw Fatal(6640, $"error reading file {file.Name}");
        }

        // a protein: a zero byte, then a code for every residue
        private string? Protein(long start, long end, string codes)
        {
            var file = Needed(_sequences, "sequence", start - 1);
            long length = end - start - 1;
            if (length < 0)
                throw Fault("the table of a BLAST database gives a sequence a negative length");
            int zero = Byte(file);
            if (zero != 0)
                Context.Error($" phase error: {Number}:{zero} found\n");
            string bytes = file.Read(length);
            if (bytes.Length != length)
            {
                Context.Error($" could not read sequence record (a): {start} {bytes.Length} != {length}\n");
                Context.Error($" error reading seq at {start}\n");
                return null;
            }

            var r = new char[bytes.Length];
            for (int i = 0; i < r.Length; i++)
                r[i] = bytes[i] < codes.Length ? codes[bytes[i]] : throw Fault("a BLAST database holds a residue code that has no residue");
            return new string(r);                                 // the library tests the last character of a string whose length it has not set yet, so a '*' at the end stays
        }

        private static char[] TwoBits(string bytes, string bases)
        {
            var r = new char[bytes.Length * 4];
            for (int i = 0; i < bytes.Length; i++)
            {
                int b = bytes[i];
                r[4 * i] = bases[(b >> 6) & 3];
                r[4 * i + 1] = bases[(b >> 4) & 3];
                r[4 * i + 2] = bases[(b >> 2) & 3];
                r[4 * i + 3] = bases[b & 3];
            }

            return r;
        }

        // a BLAST 2 nucleotide sequence: two bits a base, the low bits of the last byte count its bases, then the runs of ambiguity codes
        private string Nucleotide2(long start, long end, long ambiguities)
        {
            var file = Needed(_sequences, "sequence", start);
            long count = ambiguities - start;
            if (count <= 0 || count > file.Length)
                throw Fault("the table of a BLAST database gives a sequence no bytes");
            string bytes = Exactly(file, count);
            var r = TwoBits(bytes, BlastBases);
            long length = r.Length - (4 - (bytes[^1] & 3));
            if (ambiguities < end)
            {
                file.Position = ambiguities;
                uint runs = Unsigned(file);
                if (runs > (file.Length - file.Position) / 4)
                    throw Fault("a BLAST database announces more ambiguity runs than its sequence file holds");
                for (uint i = 0; i < runs; i++)
                {
                    uint run = Unsigned(file);
                    char code = BlastAmbiguity[(int)(run >> 28)];
                    long at = run & 0x00FFFFFF, more = (run >> 24) & 0xF;
                    if (at + more >= r.Length)
                        throw Fault("an ambiguity run of a BLAST database goes past its sequence");
                    for (long j = 0; j <= more; j++)
                        r[at + j] = code;
                }
            }

            return new string(r, 0, (int)length);
        }

        private static uint Unsigned(Reader file) => unchecked((uint)file.Int());

        // a BLAST 1 nucleotide database with its FASTA file: the lines from the offset of the entry up to the next header
        private string FromSource(long start, long end)
        {
            var file = Needed(_source, "FASTA", start);
            var r = new StringBuilder();
            if (end < start)
                throw Fault("the table of a BLAST database gives a sequence a negative length");
            string? line;
            while ((line = file.Line()) is not null)
            {
                line = line[..^1];                                    // ajReadlineTrim
                if (line.EndsWith('\r'))
                    line = line[..^1];
                if (line.StartsWith('>'))
                    break;
                r.Append(line);
            }

            return r.ToString();
        }

        // a BLAST 1 nucleotide database: two bits a base between two bytes 0xfc
        private string? Nucleotide1(long start, long end)
        {
            long first = start / 4;
            var file = Needed(_sequences, "sequence", first - 1);
            long bytes = end / 4 - start / 4 - 2;
            long length = bytes * 4;
            if ((start & 3) != 0)
                length -= 4 - (start & 3);
            if (length < 0 || bytes > file.Length)
                throw Fault("the table of a BLAST database gives a sequence a negative length");
            int sentinel = Byte(file);
            if (sentinel != 0xfc)
            {
                Context.Error($" phase error: {Number}:{length} ({sentinel}/{0xfc}) found\n");
                Context.Error($" error reading seq at {start}\n");
                return null;
            }

            long count = Math.Max(1, (length + 3) / 4);
            string packed = file.Read(count);
            if (packed.Length != count)
                throw Fault("a sequence of a BLAST database ends before its length (the message about it prints memory that is not set)");
            sentinel = Byte(file);
            if (sentinel != 0xfc)
            {
                Context.Error($" phase2 error: {Number}:{count} ({sentinel}/{0xfc}) next ");
                Context.Error($" error reading seq at {start}\n");
                return null;
            }

            return new string(TwoBits(packed, BlastBases), 0, (int)length);
        }

        public EmbossQueryParse.ReadResult Result(bool ok, List<string> buffer, Func<EmbossQueryParse.ReadResult> next) =>
            new(ok, "", Query.Filename, false, Query.DbName) { Lines = buffer, LastLine = buffer.Count > 0 ? buffer[^1] : "", Inseq = _inseq, Next = next };
    }

    /// <summary><c>seqAccessBlast</c>.</summary>
    public static EmbossQueryParse.ReadResult BlastAccess(EmbossQuery qry, EmbossQueryEnv env, EmbossFeatureReadContext context)
    {
        var blast = new Blast { Query = qry, Env = env, Context = context };
        if (qry.QueryType == EmbossQueryType.All)
        {
            blast.Cd = CdOpen(qry, env, context);
            bool opened = false;
            if (blast.Cd is null)
                context.Error("Blast database open failed");
            else
                opened = blast.Open(true);
            if (!opened)
                throw Fatal(4781, "seqBlastAll failed");
            return BlastAll(blast);
        }

        blast.Cd = CdOpen(qry, env, context);
        if (blast.Cd is null)
        {
            context.Error("seqCdQryOpen failed");
            return Failed();
        }

        var hits = CdHits(qry, env, blast.Cd);
        return BlastNext(blast, hits, true);
    }

    // seqAccessBlast: seqBlastQryNext and seqBlastLoadBuff for the next hit (the access succeeds whether or not the sequence can be read)
    private static EmbossQueryParse.ReadResult BlastNext(Blast blast, Queue<EmbossBtHit> hits, bool first)
    {
        if (hits.Count == 0)
            return Failed();
        var hit = hits.Dequeue();
        if (hit.Dbno != blast.Div)
        {
            blast.Div = (int)hit.Dbno;
            blast.Open(false);                                    // the answer is not tested: the files that were open stay (none: the database has no entries)
        }

        blast.Number = (long)hit.Offset - 1;
        if (!blast.Query.CaseId)
            blast.Query.QryDone = true;
        var buffer = new List<string>();
        if (!blast.ReadEntry(buffer) && buffer.Count == 0 && !first)
            throw Fault("an index of a BLAST database names an entry that the database does not have: the reader reads the entry before it again");
        return blast.Result(true, buffer, () => BlastNext(blast, hits, false));
    }

    // seqBlastAll: every entry of every file that is included
    private static EmbossQueryParse.ReadResult BlastAll(Blast blast)
    {
        if (!blast.HasHeaders)
            return Failed();
        var buffer = new List<string>();
        if (!blast.ReadEntry(buffer))
        {
            if (!blast.Open(true))
                return Failed();
            blast.Number = 0;
            if (!blast.HasHeaders)
                return Failed();
            if (!blast.ReadEntry(buffer))
                return Failed();
        }

        blast.Number++;
        if (!blast.Query.CaseId)
            blast.Query.QryDone = true;
        return blast.Result(true, buffer, () => BlastAll(blast));
    }
}
