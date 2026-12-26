using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

internal sealed partial class ReportRun
{
    private const string Algorithm = "Smith-Waterman (SSE2, Michael Farrar 2006) (7.2 Nov 2010/SIMDe Nov 2020)";
    private const string VerStr = "36.3.8i Nov, 2022";

    // one listed hit: the record of the scan, its library piece and its alignments (the chain of do_walign)
    private sealed class Hit
    {
        public required FastaShuffleStatistics.EngineRecord Rec;
        public required FastaShuffleStatistics.Unit Unit;
        public required Ssearch36Aligner.Scoring Scoring;
        public int RepeatThreshold;
        public Ssearch36Alignment? Chain;
    }

    private FastaShuffleStatistics.Setup _setup = null!;
    private FastaShuffleStatistics.EngineOutcome _eo = null!;
    private char[] _letters = [];
    private bool _nt;
    private int[] _queryCodes = [];
    private string _qtitle = string.Empty;
    private string _qtitleRaw = string.Empty;
    private long _qOff = 1;
    private string _parameters = string.Empty;

    private Ssearch36Result Report(Ssearch36Query q, Ssearch36Library lib)
    {
        var o = _o;
        _nt = q.Nucleotide;
        _qOff = q.QOff;
        int seed = FastaShuffleStatistics.SeedFromMicroseconds(_req.Microseconds);
        // initfa.c: without statistics (-z -1) no further alignments of a hit are looked for
        if (o.ZFlag < 0)
            o.DoRep = false;
        if (!_nt && o.Revcomp)
        {
            // initfa.c: the sanity check of the strands
            _err.Append("*** Warning -- cannot reverse complement protein\n");
            o.Revcomp = false;
        }

        // -S: the query in the codes of the extended alphabet; a query without a single upper-case residue is converted to upper case with a warning (comp_lib9.c)
        int[]? extQuery = null;
        _qtitleRaw = q.Title;
        if (o.ExtSq)
        {
            extQuery = _nt ? Ssearch36Extended.EncodeNucleotideQuery(q.Residues) : Ssearch36Extended.EncodeProtein(q.Residues, query: true);
            int nsq = _nt ? Ssearch36Extended.NucleotideNsq : Ssearch36Extended.ProteinNsq;
            if (extQuery.Length > 0 && Ssearch36Extended.CountNotSeg(extQuery, nsq) == 0)
            {
                extQuery = _nt
                    ? Ssearch36Extended.UpperSeq(extQuery, Ssearch36Extended.NucleotideSqx, ch => FastaNucleotideScoring.CodeOf(ch))
                    : Ssearch36Extended.UpperSeq(extQuery, Ssearch36Extended.ProteinSqx, Ssearch36Extended.ProteinCodeOfUpper);
                _err.Append("+++ warning [comp_lib9.c:750] - all lower-case query converted to upper case: ").Append(InfoQLabel()).Append('\n');
            }
        }

        // validate_params: the reader keeps a hyphen as the value 45 and a star as 25 in the query; a code above nsq_e (the number of codes of the alphabet, twice that with -S: protein 28 / 56, nucleotide 17 / 34) makes the
        // program name every such position and stop (a star is valid in a protein query; with -S a protein hyphen is valid)
        {
            int nsqE = (_nt ? Ssearch36Extended.NucleotideNsq : Ssearch36Extended.ProteinNsq) * (o.ExtSq ? 2 : 1);
            var bad = new List<(int At, int Code)>();
            int position = 0;
            foreach (char c in q.Residues)
            {
                if (char.IsAsciiLetter(c))
                {
                    position++;
                    continue;
                }

                int code = 0;
                if (c == '-')
                    code = 45;
                else if (c == '*')
                    code = 25;

                if (code != 0 && code > nsqE)
                    bad.Add((position, code));
                if (code != 0)
                    position++;
            }

            if (bad.Count > 0)
            {
                _cur = _out;
                PrintHeader1();
                foreach (var (at, code) in bad)
                    _err.Append(" *** ERROR [initfa.c:2920] (validate_params) - aa0[").Append(I(at)).Append("] = ").Append((char)code).Append('[').Append(I(code)).Append(" > ").Append(I(nsqE)).Append("] out of range\n");
                _err.Append(" *** ERROR [comp_lib9.c:926] - validate_params() failed:\n --  ").Append(ArgvLine()[1..]).Append('\n');
                return new Ssearch36Result(_out.ToString(), _err.ToString(), 1, _files);
            }
        }

        // validate_params with -S and a matrix file without the letter X: the boundary row of the extended matrix is not -BIGNUM (measured: the same lines for every such file, 21 rows 28 .. 48)
        if (!_nt && o.ExtSq && ResolveMatrix() is { Kind: MatrixKind.File } fileMatrix && !FastaProteinMatrix.FileLetters(_req.Files[fileMatrix.Name]).Contains('X'))
        {
            _cur = _out;
            PrintHeader1();
            _err.Append(" *** ERROR[initfa.c:2905] (validate_params) -  pam2[1][0][28] == 0\n");
            for (int row = 28; row <= 48; row++)
                _err.Append(" *** ERROR[initfa.c:2910] (validate_params) - pam2[1][").Append(I(row)).Append("][0] == 0\n");
            _err.Append(" *** ERROR [comp_lib9.c:926] - validate_params() failed:\n --  ").Append(ArgvLine()[1..]).Append('\n');
            return new Ssearch36Result(_out.ToString(), _err.ToString(), 1, _files);
        }

        // the units of the scan
        List<FastaShuffleStatistics.Unit> units;
        long skippedEntries = 0, skippedLength = 0;
        long[]? dbSteps = null;
        if (_nt)
        {
            var nopt = BuildNucleotideOptions(o);
            var (setup, parameters) = FastaShuffleStatistics.PrepareNucleotide(q.Residues, nopt, seed, seed, o.ExtSq, extQuery);
            _setup = setup;
            _parameters = o.ExtSq ? parameters.Replace("), open/ext", ")xS, open/ext", StringComparison.Ordinal) : parameters;
            _letters = o.ExtSq ? Ssearch36Extended.NucleotideLetters : NucleotideLetters(o.RnaLetters);   // -S prints with sqx, where the program leaves T as T for an RNA query
            _queryCodes = setup.Queries[0];
            var subset = SubsetEntries(lib, e => FastaNucleotideScoring.Encode(e.Residues), true, o.MaxN, setup.BufferCapacity, new SubsetCodes(c => c, c => c, o.ExtSq ? 2 * Ssearch36Extended.NucleotideNsq : Ssearch36Extended.NucleotideNsq + 1));
            if (HasNul(subset))
            {
                int min = -(255 - setup.ByteLimit);
                (_setup, int nul) = _setup.WithNulCode(true, min);
                subset = ReplaceNul(subset, nul);
            }

            units = subset.Units ?? FastaShuffleStatistics.SplitLibrary(subset.Scored, nucleotide: true, o.MaxN);
            if (subset.Units is null)
                AttachBuffers(units, subset.Buffers);
            (skippedEntries, skippedLength) = (subset.SkippedEntries, subset.SkippedLength);
            dbSteps = subset.Steps;
            lib = lib with { Entries = subset.Kept };
        }
        else
        {
            var popt = BuildProteinOptions(o, out var matrix);
            var (setup, m) = FastaShuffleStatistics.PrepareProtein(o.ExtSq ? "A" : ProteinResidues(q.Residues), popt, seed, seed);
            _letters = m.Alphabet.ToCharArray();
            if (o.ExtSq)
            {
                var (ncbi, _, ncbiHigh) = FastaShuffleStatistics.ProteinNcbiTable(m);
                var (align, scan) = Ssearch36Extended.BuildProteinTables(ncbi);
                setup = setup.WithExtended([extQuery!], scan, align, (frame, lib2, n) => FastaShuffleStatistics.ProteinCompositionNcbi(m, extQuery!, lib2, n));
                _letters = Ssearch36Extended.ProteinLetters;
                _ = ncbiHigh;
            }

            _setup = setup;
            _queryCodes = setup.Queries[0];
            int h = int.MinValue, l = int.MaxValue;
            if (FastaProteinMatrix.TryInfo(m, out var info))
            {
                h = info.High;
                l = info.Low;
            }
            else
            {
                for (int i = 0; i < m.Alphabet.Length; i++)
                {
                    for (int j = 0; j < m.Alphabet.Length; j++)
                    {
                        h = Math.Max(h, setup.Table[i, j]);
                        l = Math.Min(l, setup.Table[i, j]);
                    }
                }
            }

            string name = _matrixIsFile ? matrix : FastaShuffleStatistics.ProgramMatrixName(matrix) + _matrixSuffix;
            if (_matrixDnaName)
                name = "DNA";
            _parameters = $"{name} matrix ({h.ToString(CultureInfo.InvariantCulture)}:{l.ToString(CultureInfo.InvariantCulture)}){(o.ExtSq ? "xS" : string.Empty)}, open/ext: -{setup.GapOpen.ToString(CultureInfo.InvariantCulture)}/-{setup.GapExtend.ToString(CultureInfo.InvariantCulture)}";
            var subset = SubsetEntries(lib, e => o.ExtSq ? Ssearch36Extended.EncodeProtein(e.Residues, query: false) : FastaShuffleStatistics.Encode(ProteinResidues(e.Residues), m), false, o.MaxN, setup.BufferCapacity, o.ExtSq ? new SubsetCodes(c => c, c => c, 2 * Ssearch36Extended.ProteinNsq) : new SubsetCodes(c => FastaShuffleStatistics.NcbiAlphabet.IndexOf(m.Alphabet[c]), b => b < FastaShuffleStatistics.NcbiAlphabet.Length ? m.Alphabet.IndexOf(FastaShuffleStatistics.NcbiAlphabet[b]) : -2, Ssearch36Extended.ProteinNsq));
            if (HasNul(subset))
            {
                // the lowest score of the matrix over the codes 1 .. nsq-1 of the program (the bias of the byte profile)
                int min = int.MaxValue;
                if (o.ExtSq)
                {
                    int dim = setup.Table.GetLength(0);
                    for (int i = 1; i < dim - 1; i++)
                    {
                        for (int j = 1; j < dim - 1; j++)
                            min = Math.Min(min, setup.Table[i, j]);
                    }
                }
                else
                {
                    var (ncbi, _, _) = FastaShuffleStatistics.ProteinNcbiTable(m);
                    int last = Ssearch36Extended.ProteinNsq - 1;
                    for (int i = 1; i <= last; i++)
                    {
                        for (int j = 1; j <= last; j++)
                            min = Math.Min(min, ncbi[i, j]);
                    }
                }

                (_setup, int nul) = _setup.WithNulCode(o.ExtSq, min);
                subset = ReplaceNul(subset, nul);
            }

            units = subset.Units ?? FastaShuffleStatistics.SplitLibrary(subset.Scored, nucleotide: false, o.MaxN);
            if (subset.Units is null)
                AttachBuffers(units, subset.Buffers);
            (skippedEntries, skippedLength) = (subset.SkippedEntries, subset.SkippedLength);
            dbSteps = subset.Steps;
            lib = lib with { Entries = subset.Kept };
        }

        var input = new FastaShuffleStatistics.EngineInput
        {
            S = _setup,
            Library = units,
            Shuffles = o.Shuffles,
            ZFlag = o.ZFlag,
            ZFlag2 = o.ZFlag2,
            Window = o.Window,
            WorkerSeed = seed,
            MainSeed = seed,
            RangeLow = o.N1Low,
            RangeHigh = o.N1High,
            DbSize = o.ZdbSize,
            ECut = o.ECutSet ? o.ECut : null,
            Nucleotide = _nt,
            Histogram = !o.NoHist,
            MaxN = o.MaxN,
            ExtraDbEntries = skippedEntries,
            ExtraDbLength = skippedLength,
            DbLengthSteps = dbSteps,
        };
        _eo = FastaShuffleStatistics.RunEngine(input);
        _units = units;
        var map = new int[units.Count];
        int entryIndex = -1;
        for (int u = 0; u < units.Count; u++)
        {
            if (units[u].Overlap == 0)
                entryIndex++;
            map[u] = entryIndex;
        }

        _unitEntry = map;
        _entries = lib.Entries;

        // the query title as the program prints it
        _qtitleRaw = q.Title;
        _qtitle = FormatQueryTitle(q);
        WriteAll(q);
        return new Ssearch36Result(_out.ToString(), _err.ToString(), 0, _files);
    }

    private List<FastaShuffleStatistics.Unit> _units = [];
    private int[] _unitEntry = [];
    private IReadOnlyList<Ssearch36Entry> _entries = [];

    // next_seqr_chain: the subset <name>:start-stop of every sequence. The program copies the residues start .. stop to the front of the sequence; db.entries and db.length count every sequence, also those with a negative length n1
    // (they are not scored: n1 < n1_low = 0; sequences of 0 and 1 residues are scored). A sequence that ends before the start has a negative length n1: the next sequence of the chain is read from aa1b_next + n1 + 1 on, behind the NUL of the sequence before and, when
    // n1 < -1, over its last residues: the whole chain is read before it is scanned, so the scan sees the bytes that are left (n1 of them), and the alignment of the same sequence runs over the NUL terminated string at its start
    // (sw_walign reads up to the first NUL, not up to n1), which reaches into the sequences that overwrote it. The buffer of the chain is simulated here byte by byte (new_seqr_chain, next_sequence_p, agetlib, the subset copy).
    private static bool HasNul(SubsetResult r) => r.Units is { } u ? u.Any(x => Array.IndexOf(x.Codes, -1) >= 0) : r.Scored.Any(x => Array.IndexOf(x.Item2, -1) >= 0);

    private static SubsetResult ReplaceNul(SubsetResult r, int nul) => r.Units is { } u ? r with { Units = [.. u.Select(x => x with { Codes = [.. x.Codes.Select(c => c < 0 ? nul : c)] })] } : r with { Scored = [.. r.Scored.Select(x => (x.Item1, x.Item2.Select(c => c < 0 ? nul : c).ToArray()))] };

    private sealed record SubsetResult(List<(string, int[])> Scored, List<Ssearch36Entry> Kept, List<int[]?> Buffers, long SkippedEntries, long SkippedLength, long[]? Steps = null, List<FastaShuffleStatistics.Unit>? Units = null);

    private SubsetResult SubsetEntries(Ssearch36Library lib, Func<Ssearch36Entry, int[]> encode, bool nucleotide, int maxNOption, int chainCapacity, SubsetCodes codes)
    {
        var scored = new List<(string, int[])>();
        var kept = new List<Ssearch36Entry>();
        var buffers = new List<int[]?>();
        if (lib.SubStart == 0 && lib.SubStop == int.MaxValue)
        {
            foreach (var e in lib.Entries)
            {
                scored.Add((e.Title, ReadLongEntry(e, encode, nucleotide, maxNOption)));
                kept.Add(e);
                buffers.Add(null);
            }

            return new SubsetResult(scored, kept, buffers, 0, 0);
        }

        if (lib.SubStart < 0)
            throw new NotSupportedException("A library subset that starts before the first residue: the program copies from outside its buffer (refused).");
        long skippedEntries = 0, skippedLength = 0;
        var raws = lib.Entries.Select(e => ReadLongEntry(e, encode, nucleotide, maxNOption)).ToArray();
        long maxnPiece = FastaShuffleStatistics.EffectiveMaxN(nucleotide, maxNOption);
        if (raws.Any(r => r.Length >= maxnPiece - 10))
            return SubsetPieces(lib, raws, nucleotide, maxNOption, chainCapacity, codes);

        int[] n1s = raws.Select(r => Math.Min(r.Length, lib.SubStop) - lib.SubStart).ToArray();
        int[]?[] scanCodes = new int[]?[raws.Length];
        int[]?[] bufferOf = new int[]?[raws.Length];
        if (n1s.Any(n => n < 0))
            SimulateChains(lib.Entries, [.. raws.Select((r, k) => new ChainItem(k, r, false, true))], n1s, lib.SubStart, lib.SubStop, nucleotide, maxNOption, chainCapacity, codes, scanCodes, bufferOf);
        for (int i = 0; i < raws.Length; i++)
        {
            int n1 = n1s[i];
            if (n1 < 0)
            {
                skippedEntries++;
                skippedLength += n1;
                continue;
            }

            var e = lib.Entries[i];
            scored.Add((e.Title, scanCodes[i] ?? raws[i][lib.SubStart..Math.Min(raws[i].Length, lib.SubStop)]));
            kept.Add(e with { LOff = e.LOff + lib.SubStart });
            buffers.Add(bufferOf[i]);
        }

        return new SubsetResult(scored, kept, buffers, skippedEntries, skippedLength, [.. n1s.Select(n => (long)n)]);
    }

    // the chain buffer (calloc'ed aa1b_size + 1 bytes, the first byte is the guard before the buffer): the sequences are read one after the other, the next one at aa1b_next += n1 + 1. The reader (agetlib) reads every line of the
    // file into the buffer with fgets and converts it in place: after the residues of a sequence it leaves the end code 0 and, when a header line follows, the text of that header (the program reads it into the buffer too, behind
    // the end code) up to its line end and the NUL of fgets. A later sequence that starts inside an earlier one overwrites its bytes; bytes that are no residue codes (the letters of a header) in a scored sequence are read by
    // the scan from beyond its profile (undefined, refused).
    // agetlib reads a sequence line by line with fgets into a buffer that holds maxn - 10 residues (a continuation piece maxn - 160), the last fgets of a piece may be cut by the size of the buffer (it then reads the rest of the room
    // without the line end and the NUL after it is the end code ES, so the loop ends); when that partial line holds characters that are no residues (blank, digit, hyphen: skipped by the conversion) the piece is not full
    // and the program takes the sequence for finished: whatever follows in the entry is never read (measured: -N 300, a hyphen in the first 50 characters of line 5 of 60-character lines: the sequence ends after 289 residues; a nucleotide library does not
    // end there: its reader table maps the NUL differently, 100 measured positions)
    private static int[] ReadLongEntry(Ssearch36Entry e, Func<Ssearch36Entry, int[]> encode, bool nucleotide, int maxNOption)
    {
        var codes = encode(e);
        int maxn = FastaShuffleStatistics.EffectiveMaxN(nucleotide, maxNOption);
        const int Overlap = 150;
        if (nucleotide || e.LineLengths is null || e.LineLengths.Sum(static l => (long)l) < maxn - 10 || maxn - Overlap - 10 <= 0)
            return codes;
        var text = new StringBuilder(e.Residues.Length + e.LineLengths.Length);
        int at = 0;
        for (int k = 0; k < e.LineLengths.Length; k++)
        {
            text.Append(e.Residues, at, e.LineLengths[k]);
            at += e.LineLengths[k];
            if (k < e.LineLengths.Length - 1 || e.TrailingNewline)
                text.Append('\n');
        }

        var isResidue = new Dictionary<char, bool>();
        bool Residue(char c)
        {
            if (!isResidue.TryGetValue(c, out bool v))
                isResidue[c] = v = encode(e with { Residues = c.ToString() }).Length == 1;
            return v;
        }

        // fgets(seqb, room + 1): at most room characters, through a line end
        int fill = 0, total = 0, cap = maxn - 10, pos = 0;
        while (pos < text.Length)
        {
            int room = cap - fill;
            int taken = 0, residues = 0;
            bool lineEnd = false;
            while (taken < room && pos + taken < text.Length)
            {
                char c = text[pos + taken++];
                if (c == '\n')
                {
                    lineEnd = true;
                    break;
                }
            }

            // the conversion stops at the first end-of-line character ('\r' too); without one the NUL of fgets is the end code
            bool sawEnd = lineEnd;
            for (int i = 0; i < taken && !sawEnd; i++)
            {
                char c = text[pos + i];
                if (c == '\r')
                    sawEnd = true;
                else if (Residue(c))
                    residues++;
            }

            if (lineEnd)
            {
                residues = 0;
                for (int i = 0; i < taken - 1; i++)
                {
                    char c = text[pos + i];
                    if (c == '\r')
                        break;
                    if (Residue(c))
                        residues++;
                }
            }

            pos += taken;
            fill += residues;
            total += residues;
            if (sawEnd)
                continue;
            if (fill < cap)
                return codes[..Math.Min(total, codes.Length)];
            fill = 0;
            cap = maxn - Overlap - 10;
        }

        return codes;
    }

    private sealed record ChainItem(int Entry, int[] New, bool Cont, bool Last);

    private const int PieceOverlap = 150;

    private void SimulateChains(IReadOnlyList<Ssearch36Entry> entries, IReadOnlyList<ChainItem> items, int[] n1s, int subStart, int subStop, bool nucleotide, int maxNOption, int chainCapacity, SubsetCodes codes, int[]?[] scanCodes, int[]?[] bufferOf)
    {
        const int Aa1Size = 750001;
        long maxn = FastaShuffleStatistics.EffectiveMaxN(nucleotide, maxNOption);
        if (entries.Any(e => e.RawHeader is null))
            throw new NotSupportedException("A library subset that starts behind the end of a sequence in a library that is no FASTA file: the bytes the reader leaves behind a sequence are not modelled (refused).");
        int[] effective = [.. items.Select((it, k) => n1s[k] + (it.Cont ? PieceOverlap : 0))];
        var buf = new int[Aa1Size + 2];   // the bytes of the buffer (buf[0] is the guard byte before it); calloc'ed: 0
        var save = new int[PieceOverlap];   // aa1save: the last 150 residues of the previous piece of a long sequence, kept across chains
        int i = 0;
        while (i < items.Count)
        {
            Array.Clear(buf);
            long next = 0;
            var chain = new List<(int Index, long Start)>();
            for (; i < items.Count; i++)
            {
                if (chain.Count > 0)
                    next += effective[chain[^1].Index] + 1;
                if (!(chain.Count < chainCapacity && next + maxn < Aa1Size))
                    break;
                long start = next + 1;
                var item = items[i];
                if (start < 0)
                    throw new NotSupportedException("A library subset that starts behind the end of the first sequences of a chain: the program writes before its sequence buffer (undefined behaviour, refused).");
                long ptr = start;
                if (item.Cont)
                {
                    for (int j = 0; j < PieceOverlap; j++)
                        buf[start + j] = save[j];
                    ptr += PieceOverlap;
                }

                var raw = item.New;
                for (int j = 0; j < raw.Length; j++)
                    buf[ptr + j] = codes.ToByte(raw[j]);
                long e = ptr + raw.Length;
                if (item.Last && item.Entry + 1 < entries.Count)
                {
                    // the header line of the next sequence: '>' is replaced by the end code, the text follows with its line end and the NUL of fgets
                    string h = entries[item.Entry + 1].RawHeader! + "\n";
                    for (int k = 1; k < h.Length; k++)
                        buf[e + k] = (byte)h[k];
                    buf[e + h.Length] = 0;
                }
                else
                {
                    buf[e + 1] = 0;   // the NUL of fgets behind the line end of the last line
                }

                buf[e] = 0;
                int n1 = Math.Min(raw.Length, subStop);
                int id = 0;
                for (int isx = subStart; isx < n1;)
                    buf[ptr + id++] = buf[ptr + isx++];
                buf[ptr + id] = 0;
                if (!item.Last && effective[i] > 1)
                {
                    // memcpy(aa1save, &aa1[n1 - l_overlap], l_overlap): the bytes may lie before the start of the piece
                    long from = start + effective[i] - PieceOverlap;
                    if (from < 0)
                        throw new NotSupportedException("A library subset that leaves a piece of a long sequence shorter than the overlap of the next piece, at the start of a chain: the program copies the overlap from before its buffer (undefined behaviour, refused).");
                    for (int j = 0; j < PieceOverlap; j++)
                        save[j] = buf[from + j];
                }

                chain.Add((i, start));
            }

            foreach (var (index, start) in chain)
            {
                int n1 = effective[index];
                if (n1 < 0)
                    continue;
                int[] Take(long from, int count)
                {
                    var r = new int[count];
                    for (int j = 0; j < count; j++)
                    {
                        int b = buf[from + j];
                        if (b == 0)
                        {
                            r[j] = -1;
                            continue;
                        }

                        r[j] = b >= codes.ProfileCodes ? int.MaxValue : codes.FromByte(b);
                    }

                    return r;
                }

                var scan = Take(start, n1);
                int z = 0;
                while (buf[start + z] != 0)
                    z++;
                var whole = Take(start, Math.Max(n1, z) + 1);
                if (scan.Any(c => c == int.MaxValue || c < -1) || whole.Take(z).Any(c => c == int.MaxValue || c < -1))
                    throw new FastaShuffleStatistics.UndefinedBehaviourException("A library subset that starts behind the end of a sequence leaves the text of a header line inside a scored sequence: the scan or the alignment reads the score tables of the program beyond their codes (uninitialised memory; valgrind: use of uninitialised values; refused).");
                scanCodes[index] = scan;
                bufferOf[index] = whole;
            }

            if (chain.Count == 0)
                break;
        }
    }

    /// <summary>The conversion between the codes of the port and the bytes of the program (the program's codes of a protein differ from the indices of the matrix alphabet) and the number of codes of its score tables.</summary>
    private sealed record SubsetCodes(Func<int, int> ToByte, Func<int, int> FromByte, int ProfileCodes);

    // the subset of file:start-stop for a library with a sequence that does not fit one piece of the reader (next_seqr_chain): the cut is applied to every piece, and for a continuation piece to the NEW residues only (the pointer of the cut is the
    // start of the new part, behind the 150 residues of overlap that the previous piece left in aa1save): n1 = min(new, stop) - start, which may be negative, the residues start .. min(new, stop) are copied to the start of the new part, the
    // NUL is written behind them and the piece has n1 + 150 residues (a negative n1 cuts the overlap itself; the next sequence of the chain is read from there on). The overlap of the next piece is the last 150 residues of the buffer of this
    // piece; the length the list prints is the sum of the n1 of the pieces (the overlap not counted), the coordinates of a continuation piece are loffset (the sum of n1 - 150 over the pieces before) plus the start of the subset.
    private SubsetResult SubsetPieces(Ssearch36Library lib, int[][] raws, bool nucleotide, int maxNOption, int chainCapacity, SubsetCodes codes)
    {
        int maxn = FastaShuffleStatistics.EffectiveMaxN(nucleotide, maxNOption);
        if (maxn - PieceOverlap - 10 <= 0)
            throw new NotSupportedException("-N " + maxn + " leaves no room for the 150-residue overlap of a library sequence that does not fit one piece: the program never ends or dies with a segmentation fault (refused).");
        int start = lib.SubStart, stop = lib.SubStop;
        var items = new List<ChainItem>();
        for (int i = 0; i < raws.Length; i++)
        {
            var codesOf = raws[i];
            int n = codesOf.Length;
            if (n < maxn - 10)
            {
                items.Add(new ChainItem(i, codesOf, false, true));
                continue;
            }

            int done = 0;
            bool continuation = false;
            while (true)
            {
                int limit = (continuation ? maxn - PieceOverlap : maxn) - 10;
                int take = Math.Min(n - done, limit);
                bool last = take < limit;
                items.Add(new ChainItem(i, codesOf[done..(done + take)], continuation, last));
                done += take;
                if (last)
                    break;
                continuation = true;
            }
        }

        int[] n1s = [.. items.Select(it => Math.Min(it.New.Length, stop) - start)];
        int[] effective = [.. items.Select((it, k) => n1s[k] + (it.Cont ? PieceOverlap : 0))];
        var scanCodes = new int[]?[items.Count];
        var bufferOf = new int[]?[items.Count];
        bool simulate = false;
        for (int k = 0; k < items.Count; k++)
            simulate |= n1s[k] < 0 || (!items[k].Last && effective[k] < PieceOverlap);
        if (simulate)
            SimulateChains(lib.Entries, items, n1s, start, stop, nucleotide, maxNOption, chainCapacity, codes, scanCodes, bufferOf);
        var units = new List<FastaShuffleStatistics.Unit>();
        var kept = new List<Ssearch36Entry>();
        long skippedEntries = 0, skippedLength = 0;
        int firstItem = 0;
        while (firstItem < items.Count)
        {
            int entry = items[firstItem].Entry;
            int lastItem = firstItem;
            while (!items[lastItem].Last)
                lastItem++;
            long total = 0, loffset = 0;
            for (int k = firstItem; k <= lastItem; k++)
                total += n1s[k];
            if (effective[firstItem] < 0)
            {
                if (lastItem > firstItem)
                    throw new NotSupportedException("A library subset that starts behind the end of the first piece of a sequence that does not fit one piece of the reader: not modelled (refused).");
                skippedEntries++;
            }
            else
            {
                kept.Add(lib.Entries[entry] with { LOff = lib.Entries[entry].LOff + start });
            }

            for (int k = firstItem; k <= lastItem; k++)
            {
                if (effective[k] >= 0)
                {
                    var it = items[k];
                    int[] unitCodes;
                    if (scanCodes[k] is { } scan)
                    {
                        unitCodes = scan;
                    }
                    else
                    {
                        var kept1 = n1s[k] > 0 ? it.New[start..(start + n1s[k])] : [];
                        int[] before = it.Cont ? PreviousOverlap(units, effective, k) : [];
                        unitCodes = [.. before, .. kept1];
                    }

                    var unit = new FastaShuffleStatistics.Unit(lib.Entries[entry].Title, unitCodes, (int)total, it.Cont ? PieceOverlap : 0, it.Cont ? (int)loffset + start : 0);
                    if (bufferOf[k] is { } whole)
                    {
                        int z = Array.FindIndex(whole, c => c < 0);
                        unit = unit with { Buffer = whole, CountCodes = z < 0 ? whole : whole[..z] };
                    }

                    units.Add(unit);
                }

                loffset += effective[k] - PieceOverlap;
            }

            firstItem = lastItem + 1;
        }

        return new SubsetResult([], kept, [], skippedEntries, skippedLength, [.. n1s.Select(n => (long)n)], units);
    }

    private static int[] PreviousOverlap(List<FastaShuffleStatistics.Unit> units, int[] effective, int k)
    {
        // the last 150 residues of the previous piece of the same sequence (a piece with n1 >= 0 keeps all its residues before the NUL, so the previous unit holds them)
        var prev = units[^1].Codes;
        return prev[(prev.Length - PieceOverlap)..];
    }

    private static void AttachBuffers(List<FastaShuffleStatistics.Unit> units, List<int[]?> buffers)
    {
        if (buffers.All(b => b is null))
            return;
        if (units.Count != buffers.Count)
            throw new NotSupportedException("A library subset that starts behind the end of a sequence together with a sequence that does not fit one piece of the reader: not modelled (refused).");
        for (int u = 0; u < units.Count; u++)
        {
            if (buffers[u] is { } b)
            {
                int z = Array.FindIndex(b, c => c < 0);
                units[u] = units[u] with { Buffer = b, CountCodes = z < 0 ? b : b[..z] };
            }
        }
    }

    // the characters of a protein sequence the program keeps: letters (lower case read as upper case) and the stop symbol; every other character is not part of the alphabet and is skipped
    private static string ProteinResidues(string s)
    {
        var sb = new StringBuilder(s.Length);
        foreach (char c in s)
        {
            if (char.IsAsciiLetter(c) || c == '*')
                sb.Append(char.ToUpperInvariant(c));
        }

        return sb.ToString();
    }

    private static char[] NucleotideLetters(bool rna)
    {
        var letters = new char[FastaNucleotideScoring.XCode + 1];
        letters[0] = '\0';
        for (int i = 0; i < FastaNucleotideScoring.Symbols.Length; i++)
            letters[i + 1] = FastaNucleotideScoring.Symbols[i];
        if (rna)
            letters[Array.IndexOf(FastaNucleotideScoring.Symbols.ToCharArray(), 'T') + 1] = 'U';
        return letters;
    }

    private bool _matrixIsFile;
    private string _matrixSuffix = string.Empty;
    private bool _matrixDnaName;

    // -s NAME: pam_opts cuts "-MS", "-n" and "+n" off the name; a standard abbreviation takes the built-in matrix, anything else is opened as a file (initpam)
    // and when the file cannot be opened the program says so (stdout and stderr, before the header) and keeps its default matrix
    private enum MatrixKind { Default, Standard, File, Missing }

    private (MatrixKind Kind, string Name, int Offset, bool MassSpec) ResolveMatrix()
    {
        if (_o.MatrixSpec is not { } spec)
            return (MatrixKind.Default, "BL50", 0, false);
        var (name, offset, ms) = FastaProteinMatrix.PamOpts(spec);
        if (FastaProteinMatrix.StandardAbbreviations.TryGetValue(name, out string? canonical))
            return (MatrixKind.Standard, canonical, offset, ms);
        return _req.Files.ContainsKey(name) ? (MatrixKind.File, name, 0, false) : (MatrixKind.Missing, name, 0, false);
    }

    private void WarnMissingMatrix()
    {
        var (kind, name, _, _) = ResolveMatrix();
        if (kind != MatrixKind.Missing)
            return;
        _out.Append("*** Warning [apam.c:87] - cannot open scoring matrix file ").Append(name).Append('\n');
        _err.Append("*** Warning [apam.c:88] - cannot open scoring matrix file ").Append(name).Append('\n');
    }

    private FastaShuffleStatistics.Options BuildProteinOptions(Ssearch36Options o, out string matrixName)
    {
        var (kind, name, offset, ms) = ResolveMatrix();
        SubstitutionMatrix matrix;
        (int Open, int Extend) gaps;
        switch (kind)
        {
            case MatrixKind.Standard:
                matrixName = name;
                matrix = FastaProteinMatrix.Standard(name, offset, ms);
                gaps = DefaultGaps[name];
                _matrixSuffix = ms ? "-MS" : string.Empty;
                break;
            case MatrixKind.File:
                // the Parameters line names the file as it was given; the gap costs stay those of the default matrix
                _matrixIsFile = true;
                matrixName = name;
                matrix = FastaProteinMatrix.FromFile(_req.Files[name], name, o.ExtSq);
                gaps = DefaultGaps["BL50"];
                break;
            default:
                matrixName = "BL50";
                matrix = FastaProteinMatrix.Standard("BL50", 0, false);
                gaps = DefaultGaps["BL50"];
                break;
        }

        // -r names the matrix "DNA" (the values stay those of the protein matrix; the Altschul/Gish table of an unknown name is that of BL62)
        _matrixDnaName = o.Match is not null && o.RAfterS;
        return new FastaShuffleStatistics.Options
        {
            Matrix = matrix,
            GapOpen = o.GapOpenSet ? o.GapOpen : gaps.Open,
            GapExtend = o.GapExtendSet ? o.GapExtend : gaps.Extend,
            Shuffles = o.Shuffles,
            ZFlag = o.ZFlag,
            ZFlag2 = o.ZFlag2,
            Window = o.Window,
            UnknownMatrixName = _matrixDnaName,
        };
    }

    // the gap penalties the program takes for a matrix when -f / -g do not set them (measured with ssearch36 36.3.8i: the Parameters line)
    private static readonly Dictionary<string, (int Open, int Extend)> DefaultGaps = new(StringComparer.Ordinal)
    {
        ["BL50"] = (10, 2), ["BL62"] = (11, 1), ["BL80"] = (10, 2), ["P250"] = (10, 2), ["OPT5"] = (18, 2), ["VT200"] = (10, 2), ["VT160"] = (12, 2), ["P120"] = (14, 3),
        ["VT120"] = (11, 1), ["VT80"] = (11, 1), ["MD40"] = (21, 4), ["VT40"] = (13, 1), ["MD20"] = (22, 4), ["VT20"] = (15, 2), ["MD10"] = (23, 4), ["VT10"] = (16, 2),
    };

    private FastaShuffleStatistics.NucleotideOptions BuildNucleotideOptions(Ssearch36Options o)
    {
        string? fileText = null;
        string? protein = null;
        var (kind, mname, moffset, mms) = ResolveMatrix();
        switch (kind)
        {
            case MatrixKind.File:
                fileText = _req.Files[mname];
                break;
            case MatrixKind.Standard:
                if (moffset != 0 || mms)
                    throw new NotSupportedException("A protein matrix with an offset or -MS on a nucleotide query is not ported.");
                protein = mname;
                break;
        }

        var strands = FastaShuffleStatistics.NucleotideStrands.Both;
        if (o.Revcomp)
            strands = FastaShuffleStatistics.NucleotideStrands.Reverse;
        else if (o.ForwardOnly)
            strands = FastaShuffleStatistics.NucleotideStrands.Forward;
        return new FastaShuffleStatistics.NucleotideOptions
        {
            GapOpen = o.GapOpenSet ? o.GapOpen : null,
            GapExtend = o.GapExtendSet ? o.GapExtend : null,
            Match = o.Match,
            Mismatch = o.Mismatch,
            MatrixFileText = fileText,
            MatrixFileName = fileText is null ? null : mname,
            ProteinMatrix = protein,
            Strands = strands,
            Rna = o.RnaQuery,
            Shuffles = o.Shuffles,
            ZFlag = o.ZFlag,
            ZFlag2 = o.ZFlag2,
            Window = o.Window,
        };
    }

    // " - 120 aa" is appended to the title (comp_lib9.c)
    private string FormatQueryTitle(Ssearch36Query q)
    {
        string title = q.Title;
        int leng = title.Length;
        if ((_o.MarkX & Ssearch36Display.MxM9Summ) == 0 && leng > _o.LLen)
            leng -= 10;
        if (leng > 512 - 20)
            leng -= 20;
        if ((_o.MarkX & Ssearch36Display.MxMBlast2) == 0)
        {
            string tmp = $" - {_queryCodes.Length.ToString(CultureInfo.InvariantCulture)} {(_nt ? "nt" : "aa")}";
            if (tmp.Length + leng + 1 > 512)
            {
                leng = 512 - tmp.Length - 1;
                title = (title.Length > leng ? title[..leng] : title) + tmp;
            }
            else
            {
                title += tmp;
            }
        }

        return title;
    }
}
