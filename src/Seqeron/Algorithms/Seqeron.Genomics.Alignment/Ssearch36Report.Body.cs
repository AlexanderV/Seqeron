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
        if (!_nt && o.Revcomp)
        {
            // initfa.c: the sanity check of the strands
            _err.Append("*** Warning -- cannot reverse complement protein\n");
            o.Revcomp = false;
        }

        // -S: lower-case residues are letters of an extended alphabet that score as the unknown residue (pam2[1]) and enter the statistics as letters of their own; not modelled (registered leftover of WP114g), upper-case data is read as without -S
        if (o.ExtSq && (q.Residues.Any(char.IsAsciiLetterLower) || lib.Entries.Any(e => e.Residues.Any(char.IsAsciiLetterLower))))
            throw new NotSupportedException("-S with lower-case residues (the extended alphabet of the program: lower-case residues score as the unknown residue and are letters of their own in the statistics) is not ported yet (refused).");

        // the units of the scan
        List<FastaShuffleStatistics.Unit> units;
        if (_nt)
        {
            var nopt = BuildNucleotideOptions(o);
            var (setup, parameters) = FastaShuffleStatistics.PrepareNucleotide(q.Residues, nopt, seed, seed);
            _setup = setup;
            _parameters = o.ExtSq ? parameters.Replace("), open/ext", ")xS, open/ext", StringComparison.Ordinal) : parameters;
            _letters = NucleotideLetters(o.RnaQuery);
            _queryCodes = setup.Queries[0];
            units = FastaShuffleStatistics.SplitLibrary(lib.Entries.Select(e => (e.Title, FastaNucleotideScoring.Encode(e.Residues))), nucleotide: true, o.MaxN);
        }
        else
        {
            var popt = BuildProteinOptions(o, out var matrix);
            var (setup, m) = FastaShuffleStatistics.PrepareProtein(StripBlanks(q.Residues), popt, seed, seed);
            _setup = setup;
            _letters = m.Alphabet.ToCharArray();
            _queryCodes = setup.Queries[0];
            int h = int.MinValue, l = int.MaxValue;
            for (int i = 0; i < m.Alphabet.Length; i++)
            {
                for (int j = 0; j < m.Alphabet.Length; j++)
                {
                    h = Math.Max(h, setup.Table[i, j]);
                    l = Math.Min(l, setup.Table[i, j]);
                }
            }

            string name = FastaShuffleStatistics.ProgramMatrixName(matrix);
            _parameters = $"{name} matrix ({h.ToString(CultureInfo.InvariantCulture)}:{l.ToString(CultureInfo.InvariantCulture)}){(o.ExtSq ? "xS" : string.Empty)}, open/ext: -{setup.GapOpen.ToString(CultureInfo.InvariantCulture)}/-{setup.GapExtend.ToString(CultureInfo.InvariantCulture)}";
            units = FastaShuffleStatistics.SplitLibrary(lib.Entries.Select(e => (e.Title, FastaShuffleStatistics.Encode(StripBlanks(e.Residues).ToUpperInvariant(), m))), nucleotide: false, o.MaxN);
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

    private static string StripBlanks(string s)
    {
        var sb = new StringBuilder(s.Length);
        foreach (char c in s)
        {
            if (!char.IsWhiteSpace(c))
                sb.Append(c);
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

    private FastaShuffleStatistics.Options BuildProteinOptions(Ssearch36Options o, out string matrixName)
    {
        matrixName = (o.MatrixSpec ?? "BL50").ToUpperInvariant();
        if (matrixName == "BP62")
            matrixName = "BL62";
        if (o.Match is not null)
            throw new NotSupportedException("-r on a protein query changes the alphabet (not ported).");
        if (!FastaBuiltInMatrices.Names.Contains(matrixName, StringComparer.OrdinalIgnoreCase))
            throw new NotSupportedException($"Matrix '{matrixName}' is not a built-in matrix (a matrix file for protein queries is not ported).");
        return new FastaShuffleStatistics.Options
        {
            Matrix = FastaBuiltInMatrices.Get(matrixName),
            GapOpen = o.GapOpenSet ? o.GapOpen : DefaultGaps[matrixName].Open,
            GapExtend = o.GapExtendSet ? o.GapExtend : DefaultGaps[matrixName].Extend,
            Shuffles = o.Shuffles,
            ZFlag = o.ZFlag,
            ZFlag2 = o.ZFlag2,
            Window = o.Window,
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
        if (o.MatrixSpec is { } spec)
        {
            if (_req.Files.TryGetValue(spec, out string? text))
                fileText = text;
            else if (FastaBuiltInMatrices.Names.Contains(spec, StringComparer.OrdinalIgnoreCase))
                protein = spec;
            else
                throw new NotSupportedException($"The matrix '{spec}' is neither a file of the request nor a built-in matrix.");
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
            MatrixFileName = fileText is null ? null : o.MatrixSpec,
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
