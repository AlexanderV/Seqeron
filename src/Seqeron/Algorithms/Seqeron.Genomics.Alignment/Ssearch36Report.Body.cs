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

        // validate_params: a hyphen in a protein query is kept by the reader as the value 45, outside the 28 codes of the alphabet: the program names every such position and stops (without -S the codes up to 56 are valid)
        if (!_nt && !o.ExtSq)
        {
            var bad = new List<int>();
            int position = 0;
            foreach (char c in q.Residues)
            {
                if (char.IsAsciiLetter(c) || c == '*')
                    position++;
                else if (c == '-')
                    bad.Add(position++);
            }

            if (bad.Count > 0)
            {
                _cur = _out;
                PrintHeader1();
                foreach (int at in bad)
                    _err.Append(" *** ERROR [initfa.c:2920] (validate_params) - aa0[").Append(I(at)).Append("] = -[45 > 28] out of range\n");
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

        // -S: lower-case residues are letters of an extended alphabet that score as the unknown residue (pam2[1]) and enter the statistics as letters of their own; not modelled (registered leftover of WP114g), upper-case data is read as without -S
        if (o.ExtSq && (q.Residues.Any(char.IsAsciiLetterLower) || lib.Entries.Any(e => e.Residues.Any(char.IsAsciiLetterLower))))
            throw new NotSupportedException("-S with lower-case residues (the extended alphabet of the program: lower-case residues score as the unknown residue and are letters of their own in the statistics) is not ported yet (refused).");

        // the units of the scan
        List<FastaShuffleStatistics.Unit> units;
        long skippedEntries = 0, skippedLength = 0;
        if (_nt)
        {
            var nopt = BuildNucleotideOptions(o);
            var (setup, parameters) = FastaShuffleStatistics.PrepareNucleotide(q.Residues, nopt, seed, seed);
            _setup = setup;
            _parameters = o.ExtSq ? parameters.Replace("), open/ext", ")xS, open/ext", StringComparison.Ordinal) : parameters;
            _letters = NucleotideLetters(o.RnaQuery);
            _queryCodes = setup.Queries[0];
            var subset = SubsetEntries(lib, e => FastaNucleotideScoring.Encode(e.Residues));
            units = FastaShuffleStatistics.SplitLibrary(subset.Scored, nucleotide: true, o.MaxN);
            (skippedEntries, skippedLength) = (subset.SkippedEntries, subset.SkippedLength);
            lib = lib with { Entries = subset.Kept };
        }
        else
        {
            var popt = BuildProteinOptions(o, out var matrix);
            var (setup, m) = FastaShuffleStatistics.PrepareProtein(ProteinResidues(q.Residues), popt, seed, seed);
            _setup = setup;
            _letters = m.Alphabet.ToCharArray();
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
            var subset = SubsetEntries(lib, e => FastaShuffleStatistics.Encode(ProteinResidues(e.Residues), m));
            units = FastaShuffleStatistics.SplitLibrary(subset.Scored, nucleotide: false, o.MaxN);
            (skippedEntries, skippedLength) = (subset.SkippedEntries, subset.SkippedLength);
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

    // next_seqr_chain: the subset <name>:start-stop of every sequence. The program copies the residues start .. stop to the front of the sequence; db.entries and db.length count every sequence, also those of at most one residue
    // left (they are not scored). A sequence that ends before the start has a negative length: the next sequence is then read from aa1b_next + n1 + 1, over the last residues of the sequence before, and the program scores and aligns
    // a buffer that no longer holds the sequence (measured: scores and alignments of the first hits differ, valgrind clean) - this is not ported (refused)
    private static (List<(string, int[])> Scored, List<Ssearch36Entry> Kept, long SkippedEntries, long SkippedLength) SubsetEntries(Ssearch36Library lib, Func<Ssearch36Entry, int[]> encode)
    {
        var scored = new List<(string, int[])>();
        var kept = new List<Ssearch36Entry>();
        if (lib.SubStart == 0 && lib.SubStop == int.MaxValue)
        {
            foreach (var e in lib.Entries)
            {
                scored.Add((e.Title, encode(e)));
                kept.Add(e);
            }

            return (scored, kept, 0, 0);
        }

        if (lib.SubStart < 0)
            throw new NotSupportedException("A library subset that starts before the first residue: the program copies from outside its buffer (refused).");
        long skippedEntries = 0, skippedLength = 0;
        foreach (var e in lib.Entries)
        {
            int[] codes = encode(e);
            int n1 = Math.Min(codes.Length, lib.SubStop) - lib.SubStart;
            if (n1 < 0)
                throw new NotSupportedException("A library subset: a sequence that ends before the start of the subset makes the program read the next sequence over the end of this one (the buffer is scored and aligned as overwritten, not ported; refused).");
            if (n1 <= 1)
            {
                skippedEntries++;
                skippedLength += n1;
                continue;
            }

            scored.Add((e.Title, codes[lib.SubStart..Math.Min(codes.Length, lib.SubStop)]));
            kept.Add(e with { LOff = e.LOff + lib.SubStart });
        }

        return (scored, kept, skippedEntries, skippedLength);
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
