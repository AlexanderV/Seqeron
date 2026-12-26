// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Alignment;

/// <summary>
/// The EMBOSS 6.6.0 alignment output formats (<c>-aformat</c>), byte for byte (<c>ajax/core/ajalign.c</c> <c>alignWrite*</c>, <c>ajseqwrite.c</c> <c>seqWrite*</c>,
/// <c>nucleus/embaln.c</c> <c>embAlignReportGlobal</c> / <c>embAlignReportLocal</c>): <c>pair</c> / <c>simple</c> / <c>srspair</c> / <c>srs</c> / <c>markx0..3, 10</c> / <c>match</c> /
/// <c>score</c> / <c>sam</c> / <c>tcoffee</c> for pairwise alignments (the output of needle, water, stretcher, matcher, supermatcher) and <c>fasta</c> / <c>a2m</c> / <c>msf</c> /
/// <c>clustal</c> / <c>mega</c> / <c>meganon</c> / <c>nexus</c> / <c>nexusnon</c> / <c>phylip</c> / <c>phylipnon</c> / <c>selex</c> / <c>treecon</c> for any number of rows. The header (program, run date, command
/// line, matrix, gap penalties, Length / Identity / Similarity / Gaps / Score) and the tail are the ones of <c>ajAlignWriteHeader</c> / <c>ajAlignWriteTail</c>.
/// <para>
/// Use one instance per output file: <see cref="Write(EmbossPairAlignment)"/> once per <c>ajAlignWrite</c> (needle writes one alignment per <c>-bsequence</c> sequence), then <see cref="Close"/>.
/// The pair-markup formats (<c>pair</c>, <c>markx*</c>, ...) of three or more sequences need the EMBOSS <c>cons</c> consensus and are not implemented: they take exactly two sequences,
/// as every EMBOSS program that writes them (needle, water, stretcher, matcher, supermatcher) produces pairs.
/// </para>
/// </summary>
public sealed class EmbossAlignmentWriter
{
    private const string GapChars = "-~.? ";
    private const string GapTest = " .~-";

    private readonly StringBuilder _out = new();
    private readonly EmbossAlignFormat _format;
    private readonly EmbossAlignOptions _o;
    private int _count;
    private int _markCount;
    private bool _seqOnly;
    private bool _closed;

    /// <summary>A writer for one output file.</summary>
    public EmbossAlignmentWriter(EmbossAlignFormat format, EmbossAlignOptions? options = null)
    {
        _format = format;
        _o = options ?? new EmbossAlignOptions();
        // a program that reads its own alignment file finds in it what is written so far
        if (!string.IsNullOrEmpty(_o.ReportFile))
            EmbossAcdArgs.CurrentRun?.Disk.Live(_o.ReportFile, _out.ToString);
    }

    /// <summary>Parses an <c>-aformat</c> name (case-insensitive; the EMBOSS names and aliases).</summary>
    public static bool TryParseFormat(string? name, out EmbossAlignFormat format)
    {
        format = default;
        if (name is null)
            return false;
        switch (name.Trim().ToLowerInvariant())
        {
            case "unknown": format = EmbossAlignFormat.Unknown; return true;
            case "fasta": format = EmbossAlignFormat.Fasta; return true;
            case "a2m": format = EmbossAlignFormat.A2m; return true;
            case "msf": format = EmbossAlignFormat.Msf; return true;
            case "clustal": format = EmbossAlignFormat.Clustal; return true;
            case "mega": format = EmbossAlignFormat.Mega; return true;
            case "meganon": format = EmbossAlignFormat.Meganon; return true;
            case "nexus": format = EmbossAlignFormat.Nexus; return true;
            case "paup": format = EmbossAlignFormat.Paup; return true;
            case "nexusnon": format = EmbossAlignFormat.Nexusnon; return true;
            case "paupnon": format = EmbossAlignFormat.Paupnon; return true;
            case "phylip": format = EmbossAlignFormat.Phylip; return true;
            case "phylipnon": format = EmbossAlignFormat.Phylipnon; return true;
            case "selex": format = EmbossAlignFormat.Selex; return true;
            case "treecon": format = EmbossAlignFormat.Treecon; return true;
            case "debug": format = EmbossAlignFormat.Debug; return true;
            case "markx0": format = EmbossAlignFormat.Markx0; return true;
            case "markx1": format = EmbossAlignFormat.Markx1; return true;
            case "markx2": format = EmbossAlignFormat.Markx2; return true;
            case "markx3": format = EmbossAlignFormat.Markx3; return true;
            case "markx10": format = EmbossAlignFormat.Markx10; return true;
            case "match": format = EmbossAlignFormat.Match; return true;
            case "multiple": format = EmbossAlignFormat.Multiple; return true;
            case "pair": format = EmbossAlignFormat.Pair; return true;
            case "simple": format = EmbossAlignFormat.Simple; return true;
            case "sam": format = EmbossAlignFormat.Sam; return true;
            case "score": format = EmbossAlignFormat.Score; return true;
            case "srs": format = EmbossAlignFormat.Srs; return true;
            case "srspair": format = EmbossAlignFormat.SrsPair; return true;
            case "tcoffee": format = EmbossAlignFormat.TCoffee; return true;
            default: return false;
        }
    }

    /// <summary>The EMBOSS name of a format (the <c>Align_format:</c> line).</summary>
    public static string FormatName(EmbossAlignFormat format) => format.ToString().ToLowerInvariant();

    /// <summary>All formats that need exactly two rows (the pair markup, SAM, score, match, T-Coffee ...).</summary>
    public static bool IsPairFormat(EmbossAlignFormat format) => format is >= EmbossAlignFormat.Markx0 and <= EmbossAlignFormat.Markx10
        or EmbossAlignFormat.Match or EmbossAlignFormat.Pair or EmbossAlignFormat.Sam or EmbossAlignFormat.Score or EmbossAlignFormat.SrsPair;

    /// <summary>Writes the alignments (one <c>ajAlignWrite</c>) and the tail, returning the file.</summary>
    public static string Format(EmbossAlignFormat format, IReadOnlyList<EmbossPairAlignment> alignments, EmbossAlignOptions? options = null)
    {
        var w = new EmbossAlignmentWriter(format, options);
        w.Write(alignments);
        return w.Close();
    }

    /// <summary>Writes the rows in a sequence-style format (<c>fasta</c>, <c>msf</c>, <c>clustal</c>, ...) and returns the file.</summary>
    public static string Format(EmbossAlignFormat format, IReadOnlyList<EmbossAlignedSequence> rows, EmbossAlignOptions? options = null)
    {
        var w = new EmbossAlignmentWriter(format, options);
        w.WriteRows(rows);
        return w.Close();
    }

    /// <summary>One <c>ajAlignWrite</c> of a single pairwise alignment.</summary>
    public EmbossAlignmentWriter Write(EmbossPairAlignment alignment) => Write([alignment]);

    /// <summary>One <c>ajAlignWrite</c> of the alignments (EMBOSS writes the alignments of one call in one pass; needle / water call it once per alignment).</summary>
    public EmbossAlignmentWriter Write(IReadOnlyList<EmbossPairAlignment> alignments)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        ThrowIfClosed();
        if (alignments.Count == 0)
            return this;
        _visibleMatrix = _o.Matrix ?? _decided;
        var data = new List<Pair>();
        var decided = _decided;
        foreach (var alignment in alignments)
        {
            var pair = new Pair(alignment, _o, decided);
            if (_o.Matrix is null)
                decided ??= pair.Matrix;
            data.Add(pair);
        }

        _decided = decided;
        WriteData(data);
        _statsDone = true;
        return this;
    }

    private void WriteData(List<Pair> data)
    {
        switch (_format)
        {
            case EmbossAlignFormat.Unknown:
            case EmbossAlignFormat.Multiple:
            case EmbossAlignFormat.Pair:
            case EmbossAlignFormat.Simple:
                WriteSimple(data);
                break;
            case EmbossAlignFormat.Srs:
                WriteSrs(data, false);
                break;
            case EmbossAlignFormat.SrsPair:
                WriteSrs(data, true);
                break;
            case EmbossAlignFormat.Markx0: WriteMarks(data, 0); break;
            case EmbossAlignFormat.Markx1: WriteMarks(data, 1); break;
            case EmbossAlignFormat.Markx2: WriteMarks(data, 2); break;
            case EmbossAlignFormat.Markx3: WriteMarks(data, 3); break;
            case EmbossAlignFormat.Markx10: WriteMarks(data, 10); break;
            case EmbossAlignFormat.Match: WriteMatch(data); break;
            case EmbossAlignFormat.Score: WriteScore(data); break;
            case EmbossAlignFormat.Sam: WriteSam(data); break;
            case EmbossAlignFormat.TCoffee: WriteTCoffee(data); break;
            case EmbossAlignFormat.Debug: WriteTrace(data); break;
            default:
                // the sequence-style formats write the rows of the first alignment (alignWriteSeqformat(thys, 0, ...))
                _seqOnly = true;
                WriteSeqFormat(data[0].Rows);
                break;
        }
    }

    /// <summary>
    /// One <c>ajAlignWrite</c> of an alignment of any number of rows (<c>aligncopy</c>): <c>unknown</c> / <c>multiple</c> / <c>simple</c> (the consensus markup under the rows for three or more), <c>srs</c> and the sequence-style formats.
    /// The pair-markup formats take at most two rows: the program refuses them with the message of the exception.
    /// </summary>
    /// <exception cref="ArgumentException">A pair-markup format of more than two rows.</exception>
    public EmbossAlignmentWriter Write(EmbossMultiAlignment alignment) => Write([alignment]);

    /// <summary>
    /// One <c>ajAlignWrite</c> of several alignments of any number of rows (<c>aligncopypair</c>: one per pair of sequences): the sequence-style formats write the first alignment only, the matrix of the statistics is chosen once, by the first sequence of the first alignment.
    /// </summary>
    public EmbossAlignmentWriter Write(IReadOnlyList<EmbossMultiAlignment> alignments)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        ThrowIfClosed();
        if (alignments.Count == 0)
            return this;
        var data = new List<Pair>();
        _visibleMatrix = _o.Matrix ?? _decided;
        foreach (var alignment in alignments)
        {
            int n = alignment.Rows.Count;
            if (n < 1)
                throw new ArgumentException("An alignment has at least one row.", nameof(alignments));
            if (n > 2 && IsPairFormat(_format))
                throw new ArgumentException($"Alignment format {FormatName(_format)} specifies at most 2 sequences, alignment has {n}", nameof(alignments));
            data.Add(new Pair(alignment, _o, data.Count > 0 ? data[0].Matrix : _decided));
        }

        if (_o.Matrix is null)
            _decided ??= data[0].Matrix;
        WriteData(data);
        return this;
    }

    /// <summary>
    /// One <c>ajAlignWrite</c> of an alignment that holds no data (<c>aligncopypair</c> of fewer than two sequences: <c>Nseqs</c> is 0): the formats that write something before they look at the data (the header of <c>match</c>, <c>srs</c> and <c>srspair</c>,
    /// the <c>@HD</c> and <c>@PG</c> lines of SAM, the count of T-Coffee, the head of the <c>debug</c> trace) write it, the others nothing. The sequence-style formats dereference NULL in the reference and are refused by the caller.
    /// </summary>
    public EmbossAlignmentWriter WriteNone()
    {
        ThrowIfClosed();
        switch (_format)
        {
            case EmbossAlignFormat.Srs:
            case EmbossAlignFormat.SrsPair:
            case EmbossAlignFormat.Match:
                WriteHeader(null);
                break;
            case EmbossAlignFormat.Sam:
                WriteSam([]);
                break;
            case EmbossAlignFormat.TCoffee:
                _seqOnly = true;
                _out.Append("0\n! SEQ_1_TO_N\n");
                break;
            case EmbossAlignFormat.Debug:
                WriteTrace([]);
                break;
        }

        return this;
    }

    private void WriteMarks(List<Pair> data, int markx)
    {
        foreach (var d in data)
            WriteMark(d, markx);
    }

    /// <summary>Writes rows in a sequence-style format (an <c>ajSeqout</c> set: <c>fasta</c>, <c>a2m</c>, <c>msf</c>, <c>clustal</c>, <c>mega</c>, <c>meganon</c>, <c>nexus</c>, <c>nexusnon</c>, <c>phylip</c>, <c>phylipnon</c>, <c>selex</c>, <c>treecon</c>).</summary>
    public EmbossAlignmentWriter WriteRows(IReadOnlyList<EmbossAlignedSequence> rows)
    {
        ArgumentNullException.ThrowIfNull(rows);
        ThrowIfClosed();
        if (IsPairFormat(_format) || _format is EmbossAlignFormat.Srs or EmbossAlignFormat.Simple or EmbossAlignFormat.Multiple or EmbossAlignFormat.Unknown or EmbossAlignFormat.TCoffee)
            throw new ArgumentException($"Format '{FormatName(_format)}' writes pairwise alignments (use Write).", nameof(rows));
        _seqOnly = true;
        WriteSeqFormat([.. rows.Select(r => Standardize(r))]);
        return this;
    }

    private int _taken;

    // ajSeqSetNameMulti: the count of the run when the program hands it over (the readers and the sequence output use the same), a count of its own for a writer used on its own
    private EmbossNameCount NameMulti => _o.NameMulti ??= new EmbossNameCount();

    private EmbossNameCount NameDefault => _o.NameDefault ??= new EmbossNameCount();

    // alignConsStats: the matrix it chose for an alignment the program gave none (thys->IMatrix / thys->Matrix, kept for the alignments of the later writes), and the one the trace shows at the start of the current write
    private SubstitutionMatrix? _decided, _visibleMatrix;

    // thys->Tail of ajalign.c (ajAlignSetTailApp), null = never set
    private string? _tail;

    /// <summary><c>ajAlignSetTailApp</c>: appends text to the tail of the alignment (a newline first when the tail does not end with one), written by <see cref="Close"/> after the alignments (the formats with a header) and shown by the <c>debug</c> trace.</summary>
    public EmbossAlignmentWriter SetTailApp(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        if (_tail is { Length: > 0 } && _tail[^1] != '\n')
            _tail += "\n";
        _tail = (_tail ?? "") + text;
        return this;
    }

    // thys->Count of ajalign.c: the number of alignment headers worked out so far (the debug trace works one out per alignment, with the output switched off)
    private int _headerCount;

    // thys->Type of ajalign.c
    private string _alignType = "";

    /// <summary>The text written since the last call (a program that writes the alignments and another output to one stream needs the order in which they were written).</summary>
    public string Take()
    {
        string text = _out.ToString(_taken, _out.Length - _taken);
        _taken = _out.Length;
        return text;
    }

    /// <summary>Writes the tail (<c>ajAlignClose</c>) and returns the whole file.</summary>
    public string Close()
    {
        if (!_closed)
        {
            _closed = true;
            if (!_seqOnly && (HasHeader(_format) || _format == EmbossAlignFormat.Debug))
                WriteTail();
        }

        return _out.ToString();
    }

    private void ThrowIfClosed()
    {
        if (_closed)
            throw new InvalidOperationException("The writer is closed.");
    }

    // ---------------------------------------------------------------- data ----

    private sealed class Pair
    {
        public readonly EmbossAlignedSequence[] Seq;
        public readonly string[] Row;
        public readonly int[] Start;
        public readonly int[] End;
        public readonly int[] Len;
        public readonly int[] Offset;
        public readonly int[] Offend;
        public readonly int[] SubOffset;
        public readonly string[] Text;    // the sequence the alignment points to: the whole sequence of an external alignment, else the row
        public readonly bool[] Rev;
        public readonly string DefaultMatrix = "";
        public readonly string ScoreText;
        public readonly string ExtraSubHeader;
        public readonly int LenAli;
        public readonly int NumId;
        public readonly int NumSim;
        public readonly int NumGap;
        public readonly string Marks;     // | : . and blank, the pair-markup of the simple format

        /// <summary>An alignment of three or more rows (<c>aligncopy</c>): the statistics and the markup come from <c>alignConsStats</c>.</summary>
        /// <summary>The matrix the statistics used (the one <c>alignConsStats</c> chose for the first alignment stays for the following).</summary>
        public SubstitutionMatrix? Matrix;

        public Pair(EmbossMultiAlignment m, EmbossAlignOptions o, SubstitutionMatrix? decided = null)
        {
            Seq = [.. m.Rows.Select(Standardize)];
            int n = Seq.Length;
            Row = new string[n];
            Start = new int[n];
            End = new int[n];
            Len = new int[n];
            Offset = new int[n];
            Offend = new int[n];
            SubOffset = new int[n];
            Text = new string[n];
            Rev = new bool[n];
            for (int i = 0; i < n; i++)
            {
                Row[i] = Seq[i].Row;
                Text[i] = Seq[i].Full ?? Row[i];
                SubOffset[i] = Seq[i].SubOffset;
                Start[i] = Seq[i].RangeSet || Seq[i].Start > 0 ? Seq[i].Start : 1;
                End[i] = Seq[i].RangeSet || Seq[i].End > 0 ? Seq[i].End : Row[i].Length;
                Offset[i] = Seq[i].Offset;
                Offend[i] = Seq[i].Offend;
                Rev[i] = Seq[i].Reversed;
                Len[i] = Seq[i].Len >= 0 ? Seq[i].Len : Row[i].Length + Offset[i] + Offend[i] - Row[i].Count(c => GapChars.Contains(c));
            }

            if (Row.Any(r => r.Length != (m.LenAli > 0 ? m.LenAli : Row[0].Length)) && Seq.Any(x => x.Raw is null))
                throw new ArgumentException("The aligned rows must have equal length.", nameof(m));
            ScoreText = "";
            ExtraSubHeader = "";
            bool nucleotide = IsNucSeq(Seq[0], Text[0]);
            var matrix = o.Matrix ?? decided ?? SubstitutionMatrix.Get(nucleotide ? "EDNAFULL" : "EBLOSUM62");
            Matrix = matrix;
            DefaultMatrix = o.Matrix is null ? MatrixFileName(matrix) : "";
            var st = o.Scoring is { } scoring
                ? EmbossAlignmentConsensus.Calculate([.. Seq.Select(x => x.Raw ?? x.Row)], [.. Seq.Select(x => (float)x.Weight)], scoring)
                : EmbossAlignmentConsensus.Calculate([.. Seq.Select(x => x.Raw ?? x.Row)], [.. Seq.Select(x => (float)x.Weight)], matrix);
            LenAli = m.LenAli > 0 ? m.LenAli : Row[0].Length;
            NumId = st.Identical;
            NumSim = st.Similar;
            NumGap = st.Gaps;
            Marks = EmbossAlignmentConsensus.Markup(st.Consensus, '|', ':', '.', ' ');
        }

        public Pair(EmbossPairAlignment a, EmbossAlignOptions o, SubstitutionMatrix? decided = null)
        {
            Seq = [Standardize(a.First), Standardize(a.Second)];
            Row = new string[2];
            Start = new int[2];
            End = new int[2];
            Len = new int[2];
            Offset = new int[2];
            Offend = new int[2];
            SubOffset = new int[2];
            Text = new string[2];
            Rev = new bool[2];
            for (int i = 0; i < 2; i++)
            {
                Row[i] = Seq[i].Row;
                Text[i] = Seq[i].Full ?? Row[i];
                SubOffset[i] = Seq[i].SubOffset;
                Start[i] = Seq[i].RangeSet || Seq[i].Start > 0 ? Seq[i].Start : 1;
                End[i] = Seq[i].RangeSet || Seq[i].End > 0 ? Seq[i].End : Row[i].Length;
                Offset[i] = Seq[i].Offset;
                Offend[i] = Seq[i].Offend;
                Rev[i] = Seq[i].Reversed;
                Len[i] = Seq[i].Len >= 0 ? Seq[i].Len : Row[i].Length + Offset[i] + Offend[i] - Row[i].Count(c => GapChars.Contains(c));
            }

            if (Row[0].Length != Row[1].Length)
                throw new ArgumentException("The two aligned rows must have equal length.", nameof(a));
            ScoreText = ScoreString(a.Score, o.IntegerScores);
            ExtraSubHeader = a.ExtraSubHeader;
            // alignConsStats: the matrix of an alignment the program gave none is EDNAFULL or EBLOSUM62 by the type of its first sequence, and it stays for the alignments that follow
            bool nucleotideType = Seq[0].Type.Length > 0 ? Seq[0].Type[0] == 'N' : IsNuc(Row[0]);
            var matrix = o.Matrix ?? decided ?? (nucleotideType ? SubstitutionMatrix.EdnaFull : SubstitutionMatrix.Blosum62);
            Matrix = matrix;
            DefaultMatrix = o.Matrix is null ? MatrixFileName(matrix) : "";
            var al = new AlignmentResult(Row[0], Row[1], 0, AlignmentType.Global, 0, 0, 0, 0);
            var st = SequenceAligner.CalculateStatistics(al, matrix);
            LenAli = Row[0].Length;
            NumId = st.Matches;
            NumSim = st.Positives;
            NumGap = st.Gaps;
            Marks = ColumnMarks(Row[0], Row[1], matrix);
            if (o.Scoring is { } scoring)
            {
                // a matrix read from a data file: alignConsStats with its conversion table (the marks are made from its consensus)
                var cs = EmbossAlignmentConsensus.Calculate([.. Seq.Select(x => x.Raw ?? x.Row)], [.. Seq.Select(x => (float)x.Weight)], scoring);
                NumId = cs.Identical;
                NumSim = cs.Similar;
                NumGap = cs.Gaps;
                Marks = EmbossAlignmentConsensus.Markup(cs.Consensus, '|', ':', '.', ' ');
            }
            else if (a.ConsensusStats)
            {
                var cs = EmbossAlignmentConsensus.Calculate([.. Seq.Select(x => x.Raw ?? x.Row)], [.. Seq.Select(x => (float)x.Weight)], matrix);
                NumId = cs.Identical;
                NumSim = cs.Similar;
                NumGap = cs.Gaps;
            }
        }

        public EmbossAlignedSequence[] Rows => Seq;
        public int SeqBegin(int i) => Rev[i] ? Len[i] - Offend[i] - Start[i] + 1 : Offset[i] + Start[i];
        public int SeqEnd(int i)
        {
            int iend = End[i] != 0 ? End[i] : Len[i];
            return Rev[i] ? Len[i] - Offend[i] - iend + 1 : Offset[i] + iend;
        }

        public int Increment(int i) => Rev[i] ? -1 : 1;

        public int GapBegin(int i)
        {
            int ret = Rev[i] ? Offend[i] : Offset[i];
            string cp = Text[i];
            int k = Start[i] - 1;
            int n = 0;
            while (k + n < cp.Length && GapChars.Contains(cp[k + n]))
                n++;
            return ret + n;
        }

        public int GapEnd(int i)
        {
            int ret = Rev[i] ? Offset[i] : Offend[i];
            string cp = Text[i];
            int pos = End[i];
            int n = 0;
            for (; pos > 0; pos--)
            {
                // the terminating NUL counts as a gap character (strchr finds it in the test string)
                bool gap = pos >= cp.Length || GapChars.Contains(cp[pos]);
                if (!gap)
                    return ret + n - 1;
                n++;
            }

            return ret + End[i];
        }
    }

    /// <summary><c>ajSeqGapStandard</c> of a residue string: every gap character becomes <c>-</c>.</summary>
    public static string StandardizeGaps(string text) => string.Concat(text.Select(c => GapChars.Contains(c) ? '-' : c));

    /// <summary><c>ajSeqCountGaps</c>.</summary>
    public static int CountGaps(string text) => text.Count(c => GapChars.Contains(c));

    private static EmbossAlignedSequence Standardize(EmbossAlignedSequence s)
    {
        var sb = new StringBuilder(s.Row.Length);
        foreach (char c in s.Row)
            sb.Append(GapChars.Contains(c) ? '-' : c);
        return s with { Row = sb.ToString() };
    }

    private static bool InSet(string row, string set)
    {
        foreach (char c in row)
            if (!set.Contains(char.ToUpperInvariant(c)))
                return false;
        return true;
    }

    // ajSeqIsNuc: the type of the sequence when it has one, else its residues
    private static bool IsNucSeq(EmbossAlignedSequence s, string row) => s.Type.Length > 0 ? s.Type[0] == 'N' : IsNuc(row);

    private static bool IsNuc(string row) => EmbossSequenceReader.IsNucleotide(row);

    private static bool IsProt(string row) => InSet(row, "ACDEFGHIKLMNPQRSTVWYBJOUXZ?*.~-");

    private static string Left(string s, int width) => (s.Length > width ? s[..width] : s).PadRight(width);

    private static string Right(object v, int width) => Convert.ToString(v, CultureInfo.InvariantCulture)!.PadLeft(width);

    private static string Float(double v, int decimals) => CFormat.Fixed(v, decimals);

    // ajAlignSetScoreR / ajAlignSetGapR: "%.3f" of a float, then up to two trailing zeros removed
    private static string ScoreString(double v, bool integer = false)
    {
        if (integer)
            return ((int)Math.Round(v, MidpointRounding.AwayFromZero)).ToString(CultureInfo.InvariantCulture);
        string t = CFormat.Fixed((float)v, 3);
        for (int i = 1; i < 3; i++)
        {
            if (t[^1] != '0')
                break;
            t = t[..^1];
        }

        return t;
    }

    private static bool HasHeader(EmbossAlignFormat f) => f is EmbossAlignFormat.Unknown or EmbossAlignFormat.Markx0 or EmbossAlignFormat.Markx1 or EmbossAlignFormat.Markx2 or EmbossAlignFormat.Markx3
        or EmbossAlignFormat.Markx10 or EmbossAlignFormat.Match or EmbossAlignFormat.Multiple or EmbossAlignFormat.Pair or EmbossAlignFormat.Simple or EmbossAlignFormat.Score
        or EmbossAlignFormat.Srs or EmbossAlignFormat.SrsPair;

    // ------------------------------------------------------------- dates ----

    // ajTimeRefTodayFmt("report"): "%a %e %b %Y %H:%M:%S"
    private string ReportDate() => EmbossDates.Report(_o.RunDate);

    // %D of ajTimeRefToday: "%d/%m/%y"
    private string ShortDate()
    {
        var d = _o.RunDate;
        return string.Create(CultureInfo.InvariantCulture, $"{d.Day:D2}/{d.Month:D2}/{d.Year % 100:D2}");
    }

    // ------------------------------------------------------------ header ----

    private string SeqName(EmbossAlignedSequence s) => _o.ShowUsa ? s.Usa : s.Name;

    // the names of the two sequences of one printf: ajSeqGetUsaS returns the one static string of seqMakeUsa when the sequence has no USA of its own, the arguments are evaluated right to left, so both show the first
    private string SecondName(EmbossAlignedSequence first, EmbossAlignedSequence second) => _o.ShowUsa && _o.TemporaryUsa ? first.Usa : SeqName(second);

    private void WriteHeader(Pair? d)
    {
        if (!HasHeader(_format))
            return;
        var o = _out;
        if (_count == 0)
        {
            o.Append("########################################\n");
            o.Append("# Program: ").Append(_o.Program).Append('\n');
            o.Append("# Rundate: ").Append(ReportDate()).Append('\n');
            o.Append("# Commandline: ").Append(_o.Program).Append('\n');
            if (_o.CommandLine.Count > 0)
                o.Append("#    ").Append(string.Join("\n", _o.CommandLine).Replace("\n", "\n#    ")).Append('\n');
            if (EmbossAcdArgs.CurrentRun?.SavedInputs is { Count: > 0 } inputs)      // ajAlign: the replies of the prompts behind the command line
                o.Append("#    ").Append(string.Join("\n#    ", inputs)).Append('\n');
            o.Append("# Align_format: ").Append(_o.FormatString.Length > 0 ? _o.FormatString : FormatName(_format)).Append('\n');
            o.Append("# Report_file: ").Append(_o.ReportFile).Append('\n');
            o.Append("########################################\n");
        }

        o.Append("\n#=======================================\n#\n");
        o.Append("# Aligned_sequences: ").Append(d?.Seq.Length ?? 0).Append('\n');
        for (int i = 0; d is not null && i < d.Seq.Length; i++)
        {
            var s = d.Seq[i];
            string extra = "";
            if (_o.ShowAccession)
                extra += " (" + s.Accession + ")";
            if (_o.ShowDescription)
                extra += " " + s.Description;
            o.Append("# ").Append(i + 1).Append(": ").Append(SeqName(s)).Append(extra).Append('\n');
        }

        string matrixName = PrintedMatrixName();
        if (matrixName.Length == 0 && d is not null && _format is not (EmbossAlignFormat.Match or EmbossAlignFormat.Score))
            matrixName = d.DefaultMatrix;                                      // alignConsStats names the matrix it uses; match and score never call it
        if (matrixName.Length > 0)
            o.Append("# Matrix: ").Append(matrixName).Append('\n');
        if (_o.GapPenalty is { } gp)
            o.Append("# Gap_penalty: ").Append(ScoreString(gp, _o.IntegerScores)).Append('\n');
        if (_o.ExtendPenalty is { } ep)
            o.Append("# Extend_penalty: ").Append(ScoreString(ep, _o.IntegerScores)).Append('\n');
        if (_o.Header.Length > 0)
            o.Append("#\n# ").Append(_o.Header.Replace("\n", "\n# ")).Append("\n#\n");
        if (d is null)
        {
            // nothing aligned: no standard sub-header
        }
        else if (_format is not (EmbossAlignFormat.Match or EmbossAlignFormat.Score))
        {
            string sub = SubHeader(d);
            o.Append("#\n# ").Append(sub.Replace("\n", "\n# ")).Append("\n#\n");
        }
        else if (d.ExtraSubHeader.Length > 0)
        {
            // the plain-rows alignment of match / score has no standard sub-header, only the program's own (needleall -nobrief)
            o.Append("#\n# ").Append(d.ExtraSubHeader.Replace("\n", "\n# ")).Append("\n#\n");
        }

        o.Append("#=======================================\n\n");
        _count++;
    }

    // ajAlignSetSubStandard (+ the program's own sub-header appended before it by ajAlignSetSubHeaderApp: SubHeaderPre puts the standard text in front)
    private static string SubHeader(Pair d)
    {
        var sb = new StringBuilder();
        sb.Append("Length: ").Append(d.LenAli).Append('\n');
        if (d.LenAli > 0)
        {
            sb.Append("Identity:   ").Append(Right(d.NumId, 5)).Append('/').Append(d.LenAli).Append(" (").Append(Right(Pct(d.NumId, d.LenAli), 4)).Append("%)\n");
            sb.Append("Similarity: ").Append(Right(d.NumSim, 5)).Append('/').Append(d.LenAli).Append(" (").Append(Right(Pct(d.NumSim, d.LenAli), 4)).Append("%)\n");
            sb.Append("Gaps:       ").Append(Right(d.NumGap, 5)).Append('/').Append(d.LenAli).Append(" (").Append(Right(Pct(d.NumGap, d.LenAli), 4)).Append("%)\n");
        }

        if (d.ScoreText.Length > 0)
            sb.Append("Score: ").Append(d.ScoreText).Append('\n');
        if (d.ExtraSubHeader.Length > 0)
            sb.Append(d.ExtraSubHeader);
        return sb.ToString();
    }

    // (float) 100. * (float) n / (float) len, printed "%4.1f"
    private static string Pct(int n, int len)
    {
        float pct = 100f * n / len;
        return Float(pct, 1);
    }

    // a program that named a matrix without giving one (prophet) sees the name replaced by the default matrix when alignConsStats opens it: the formats that compute statistics before they print, and the trace from its second alignment on
    private bool _statsDone;

    private string PrintedMatrixName()
    {
        if (_o.MatrixName is { } name)
        {
            if (_o.MatrixNameOnly && _format != EmbossAlignFormat.TCoffee && (_format != EmbossAlignFormat.Debug || _statsDone) && _decided is { } decided)
                return MatrixFileName(decided);
            return name;
        }

        return _o.Matrix is { } m ? MatrixFileName(m) : "";
    }

    private static string MatrixFileName(SubstitutionMatrix m)
    {
        if (SubstitutionMatrix.BuiltInNames.Contains(m.Name))
            return m.Name;
        string embl = "E" + m.Name;
        return SubstitutionMatrix.BuiltInNames.Contains(embl) ? embl : m.Name;
    }

    // ajAlignWriteTail: the tail text (ajAlignSetTailApp) between the rules, its lines behind "# "
    private void WriteTail()
    {
        _out.Append('\n').Append("#---------------------------------------\n");
        if (_tail is { Length: > 0 })
            _out.Append("#\n# ").Append(_tail.Replace("\n", "\n# ")).Append("\n#\n");
        _out.Append("#---------------------------------------\n");
    }

    // ------------------------------------------------------------- debug ----

    private static string Yn(bool b) => b ? "Yes" : "No";

    // alignWriteTrace: the internal data of the alignment ("-aformat debug")
    private void WriteTrace(List<Pair> data)
    {
        var o = _out;
        string Str(string? v) => v is null ? "<null>" : v;
        // ajAlignSetType: the first sequence that has a type, else ajSeqIsNuc of the first (nothing aligned: none); it is decided by the first write and kept
        if (_alignType.Length == 0 && data.Count > 0)
        {
            _alignType = data[0].Seq.Select(x => x.Type).FirstOrDefault(t => t.Length > 0) ?? "";
            if (_alignType.Length == 0)
                _alignType = IsNucSeq(data[0].Seq[0], data[0].Text[0]) ? "N" : "P";
        }

        string type = _alignType;
        o.Append("Trace output\n============\n");
        o.Append("a: Type:'").Append(type).Append("' Formatstr:'").Append(_o.FormatString.Length > 0 ? _o.FormatString : FormatName(_format)).Append("' Format:").Append((int)_format).Append('\n');
        o.Append("b: File:").Append(_o.ReportFile).Append('\n');
        o.Append("Show:     ShowAcc:").Append(Yn(_o.ShowAccession)).Append("  ShowDes:").Append(Yn(_o.ShowDescription)).Append("  ShowUsa:").Append(Yn(_o.ShowUsa)).Append('\n');
        o.Append("Booleans: Multi:No  Global:").Append(Yn(_o.Global)).Append("  SeqOnly:No  SeqExternal:").Append(Yn(_o.SeqExternal)).Append('\n');
        o.Append("Numbers:  NMin:").Append(_o.MinSequences).Append("  NMax:").Append(_o.MaxSequences).Append("  Nseqs:").Append(data.Count == 0 ? 0 : data[0].Seq.Length).Append("  Count:").Append(_headerCount).Append("  Width:").Append(_o.Width != 0 ? _o.Width : 50).Append('\n');
        // ajMatrixGetName / ajMatrixGetSize: the name of the matrix file and its number of lines (the header line and one line per symbol); the program set it as an integer or as a float matrix
        var shown = _o.Matrix ?? _visibleMatrix;
        string matrixFile = shown is { } tm ? MatrixFileName(tm) : "";
        string sizeText = shown is { } sm ? (sm.Alphabet.Length + 1).ToString(CultureInfo.InvariantCulture) : "0";
        if (_o.Scoring is { } scoring)
            sizeText = scoring.Size.ToString(CultureInfo.InvariantCulture);
        string noMatrix = "''(0)";
        string matrixText = $"'{matrixFile}'({sizeText})";
        bool integerMatrix = _o.Matrix is null || _o.IntegerMatrix;                                    // the matrix alignConsStats opens is an integer matrix (ajMatrixNewFile)
        o.Append("Matrices: IMatrix:").Append(integerMatrix ? matrixText : noMatrix).Append("  FMatrix:").Append(integerMatrix ? noMatrix : matrixText).Append('\n');
        string matrixName = _o.Matrix is null && _o.MatrixName is null && _visibleMatrix is { } vm ? MatrixFileName(vm) : PrintedMatrixName();
        o.Append("Strings:  Matrix:'").Append(matrixName.Length > 0 ? matrixName : "<null>").Append("'  GapPen:'").Append(_o.GapPenalty is { } gp ? ScoreString(gp, _o.IntegerScores) : "<null>")
            .Append("'  ExtPen:'").Append(_o.ExtendPenalty is { } ep ? ScoreString(ep, _o.IntegerScores) : "<null>").Append("'\n");
        o.Append("Header: '").Append(Str(_o.HeaderIsSet ? _o.Header : null)).Append("'\n");
        string subHeader = data.Count > 0 && data[0].ExtraSubHeader.Length > 0 ? data[0].ExtraSubHeader : "<null>";
        string tailText = _tail ?? "<null>";                                                           // the trace prints thys->Tail for the sub-tail too (alignWriteTrace)
        o.Append("SubHeader: '").Append(subHeader).Append("'\nTail: '").Append(tailText).Append("'\nSubTail: '").Append(tailText).Append("'\n");
        o.Append("Key: seqlen/len offset> start..end <offend (suboffset) rev Begin..End GapBegin..End\n");
        for (int iali = 0; iali < data.Count; iali++)
        {
            var d = data[iali];
            string score = d.ScoreText.Length > 0 ? d.ScoreText : "<null>";
            // the statistics the program set (ajAlignSetStats(align, -1, length, identities, -1, -1): the similarity and the gaps stay unknown) or none; the score is that of ajAlignSetScore* (no score: '<null>')
            string stats = _o.StatisticsSetByProgram ? $"NumId:{d.NumId}  NumSim:-1  NumGap:-1" : "NumId:0  NumSim:0  NumGap:0";
            o.Append("\nalign").Append(iali).Append(": Nseqs:").Append(d.Seq.Length).Append("  LenAli:").Append(d.LenAli).Append("  ").Append(stats).Append("  Score:'").Append(score).Append("'\n");
            o.Append("fixed").Append(iali).Append(": Nseqs:").Append(d.Seq.Length).Append("  LenAli:").Append(d.LenAli).Append("  NumId:").Append(d.NumId).Append("  NumSim:").Append(d.NumSim).Append("  NumGap:").Append(d.NumGap)
                .Append("  Score:'").Append(score).Append("'\n");
            for (int iseq = 0; iseq < d.Seq.Length; iseq++)
            {
                string row = d.Text[iseq];                                                                  // an external alignment points to the whole sequence
                int residues = row.Count(c => !GapChars.Contains(c));
                o.Append("Num").Append(iali).Append('.').Append(iseq).Append(": ").Append(residues).Append('/').Append(d.Len[iseq]).Append(' ').Append(d.Offset[iseq]).Append("> ").Append(d.Start[iseq]).Append("..").Append(d.End[iseq])
                    .Append(" <").Append(d.Offend[iseq]).Append(" (").Append(d.SubOffset[iseq]).Append(") Rev:").Append(Yn(d.Rev[iseq])).Append(' ').Append(d.SeqBegin(iseq)).Append("..").Append(d.SeqEnd(iseq)).Append(' ').Append(d.GapBegin(iseq)).Append("..").Append(d.GapEnd(iseq)).Append('\n');
                o.Append("Seq").Append(iali).Append('.').Append(iseq).Append(": ").Append(row.Length).Append(" '");
                if (row.Length <= 40)
                    o.Append(row);
                else
                    o.Append(row[..20]).Append("...").Append(row[^20..]);
                o.Append("'\n");
            }

            _headerCount++;
        }
    }

    // ------------------------------------------------------ simple / srs ----

    private void WriteSimple(List<Pair> data)
    {
        int iwidth = _o.Width != 0 ? _o.Width : 50;
        foreach (var d in data)
        {
            WriteHeader(d);
            string cons = d.Marks;
            int ilen = d.LenAli;
            int nseq = d.Seq.Length;
            int[] incs = [.. Enumerable.Range(0, nseq).Select(d.Increment)];
            int[] ipos = [.. Enumerable.Range(0, nseq).Select(k => d.SeqBegin(k) - incs[k])];
            for (int i = 0; i < ilen; i += iwidth)
            {
                string mrk = "";
                for (int iseq = 0; iseq < nseq; iseq++)
                {
                    int istart = i;
                    int iend = Math.Min(ilen - 1, istart + iwidth - 1);
                    string tmp = Slice(d.Row[iseq], istart, iend).Replace('.', '-');
                    mrk = cons.Substring(istart, iend - istart + 1);
                    int icnt = incs[iseq] * (tmp.Length - tmp.Count(c => c == '-') - tmp.Count(c => c == ' '));
                    if (nseq == 2 && iseq == 1)
                        _out.Append("                     ").Append(mrk).Append('\n');
                    if (tmp.Length > 0)
                        _out.Append(Left(SeqName(d.Seq[iseq]), 13)).Append(' ').Append(Right(ipos[iseq] + incs[iseq], 6)).Append(' ').Append(tmp).Append(' ').Append(Right(ipos[iseq] + icnt, 6)).Append('\n');
                    else
                        _out.Append(Left(SeqName(d.Seq[iseq]), 13)).Append('\n');
                    ipos[iseq] += icnt;
                }

                if (nseq > 2)
                    _out.Append("                     ").Append(mrk).Append('\n');
                _out.Append('\n');
            }
        }
    }

    private void WriteSrs(List<Pair> data, bool pairMode)
    {
        int iwidth = _o.Width != 0 ? _o.Width : 50;
        foreach (var d in data)
        {
            WriteHeader(d);
            string cons = d.Marks;
            int ilen = d.LenAli;
            int nseq = d.Seq.Length;
            int[] incs = [.. Enumerable.Range(0, nseq).Select(d.Increment)];
            int[] ipos = [.. Enumerable.Range(0, nseq).Select(k => d.SeqBegin(k) - incs[k])];
            for (int i = 0; i < ilen; i += iwidth)
            {
                for (int iseq = 0; iseq < nseq; iseq++)
                {
                    int istart = i;
                    int iend = Math.Min(ilen - 1, istart + iwidth - 1);
                    string tmp = Slice(d.Row[iseq], istart, iend).Replace('.', '-');
                    string mrk = cons.Substring(istart, iend - istart + 1);
                    int icnt = incs[iseq] * (tmp.Length - tmp.Count(c => c == '-') - tmp.Count(c => c == ' '));
                    if (pairMode && iseq == 1)
                        _out.Append("                     ").Append(mrk).Append('\n');
                    if (tmp.Length > 0)
                    {
                        if (icnt != 0)
                            _out.Append(Left(SeqName(d.Seq[iseq]), 13)).Append(' ').Append(Right(ipos[iseq] + incs[iseq], 6)).Append(' ').Append(tmp).Append(' ').Append(Right(ipos[iseq] + icnt, 6)).Append('\n');
                        else
                            _out.Append(Left(SeqName(d.Seq[iseq]), 13)).Append(' ').Append(Right(ipos[iseq], 6)).Append(' ').Append(tmp).Append(' ').Append(Right(ipos[iseq], 6)).Append('\n');
                    }
                    else
                    {
                        _out.Append(Left(SeqName(d.Seq[iseq]), 13)).Append('\n');
                    }

                    ipos[iseq] += icnt;
                }

                _out.Append('\n');
            }
        }
    }

    // --------------------------------------------------------------- markx ----

    private static string MarkLine(string cons, char id, char sim, char mis, char gap)
    {
        // alignSim over the | : . markup of the pair: identity -> id, similar -> sim, mismatch -> mis, anything else -> gap
        var sb = new StringBuilder(cons.Length);
        foreach (char c in cons)
            sb.Append(c switch { '|' => id, ':' => sim, '.' => mis, _ => gap });
        return sb.ToString();
    }

    private void WriteMark(Pair d, int markx)
    {
        int iwidth = _o.Width != 0 ? _o.Width : 50;
        _markCount++;
        int nseq = 2;
        int ilen = d.LenAli;
        WriteHeader(d);
        bool isNuc = IsNucSeq(d.Seq[0], d.Text[0]);
        float ident = (float)d.NumId / d.LenAli;
        string cons;
        if (markx == 1)
            cons = MarkLine(d.Marks, ' ', ' ', 'X', ' ');
        else if (markx == 2)
        {
            // alignConsSet(second row) then alignDiff against the first row: '.' where the residues agree
            // an external alignment (wordmatch, seqmatchall): alignConsSet puts SubOffset[0] gaps in front of the columns of the second sequence and alignDiff compares them with the WHOLE first sequence
            var c = (new string('-', d.SubOffset[0]) + d.Row[1]).ToCharArray();
            for (int i = 0; i < Math.Min(c.Length, d.Text[0].Length); i++)
            {
                char a = c[i];
                char b = d.Text[0][i];
                if (a is ' ' or '-' || b is ' ' or '-')
                    continue;
                if (char.ToUpperInvariant(a) == char.ToUpperInvariant(b))
                    c[i] = '.';
            }

            cons = new string(c);
        }
        else
        {
            cons = MarkLine(d.Marks, ':', '.', ' ', ' ');
        }

        int[] incs = [d.Increment(0), d.Increment(1)];
        int[] ipos = [d.SeqBegin(0) - incs[0], d.SeqBegin(1) - incs[1]];
        bool[] num = new bool[2];
        var o = _out;
        if (markx == 10)
        {
            o.Append(">>>").Append(d.Seq[0].Name).Append(", ").Append(d.Len[0]).Append(isNuc ? " nt" : " aa").Append(" vs ").Append(d.Seq[1].Name).Append(", ").Append(d.Len[1]).Append(isNuc ? " nt" : " aa").Append('\n');
            o.Append("; mp_name: EMBOSS\n");
            o.Append("; mp_ver: ").Append(_o.ProgramVersion).Append('\n');
            o.Append("; pg_name: ").Append(_o.Program).Append('\n');
            o.Append("; pg_ver: ").Append(_o.ProgramVersion).Append('\n');
            string pgMatrix = PrintedMatrixName();
            o.Append("; pg_matrix: ").Append(pgMatrix.Length > 0 ? pgMatrix : d.DefaultMatrix).Append('\n');
            o.Append("; pg_gap-pen: -").Append(_o.GapPenalty is null && _o.UnsetStrings ? "<null>" : ScoreString(_o.GapPenalty ?? 0, _o.IntegerScores)).Append(" -")
                .Append(_o.ExtendPenalty is null && _o.UnsetStrings ? "<null>" : ScoreString(_o.ExtendPenalty ?? 0, _o.IntegerScores)).Append('\n');
            o.Append(">>#").Append(_markCount).Append('\n');
            o.Append("; sw_score: ").Append(d.ScoreText.Length == 0 && _o.UnsetStrings ? "<null>" : d.ScoreText).Append('\n');
            o.Append("; sw_ident: ").Append(Float(ident, 3)).Append('\n');
            o.Append("; sw_overlap: ").Append(d.LenAli).Append('\n');
        }

        bool lastline = false;
        if (markx <= 2)
        {
            for (int i = 0; i < ilen; i += iwidth)
            {
                for (int iseq = 0; iseq < nseq; iseq++)
                {
                    int istart = i;
                    int iend = istart + iwidth - 1;
                    if (iend >= ilen - 1)
                    {
                        iend = ilen - 1;
                        lastline = true;
                    }

                    string tmp = Slice(d.Row[iseq], istart, iend).Replace('.', '-');
                    string mrkcons = cons.Substring(istart, iend - istart + 1);
                    int icnt = tmp.Length - tmp.Count(c => c == '-') - tmp.Count(c => c == ' ');
                    int increment = incs[iseq];
                    if (iseq == 0)
                    {
                        int jpos = ipos[iseq];
                        var tmpnum = new StringBuilder();
                        int jj = 7;
                        foreach (char c in tmp)
                        {
                            jj++;
                            if (c != '-' && c != ' ')
                            {
                                jpos += increment;
                                if (jpos % 10 == 0)
                                {
                                    tmpnum.Append(Right(jpos, jj));
                                    jj = 0;
                                    num[iseq] = true;
                                }
                            }
                        }

                        if (lastline && !num[iseq])
                        {
                            tmpnum.Append(Right(jpos, jj));
                            jj = 0;
                        }

                        if (jj != 0)
                            tmpnum.Append(' ', jj);
                        o.Append(tmpnum).Append('\n');
                    }

                    string name6 = Right(SeqName(d.Seq[iseq]) is { Length: > 6 } nm ? nm[..6] : SeqName(d.Seq[iseq]), 6);
                    if (markx == 2 && nseq == 2 && iseq == 1)
                    {
                        o.Append(name6).Append(' ').Append(mrkcons).Append('\n');
                    }
                    else
                    {
                        if (nseq == 2 && iseq == 1)
                            o.Append("       ").Append(mrkcons).Append('\n');
                        if (tmp.Length > 0)
                            o.Append(name6).Append(' ').Append(tmp).Append('\n');
                        else
                            o.Append(name6).Append('\n');
                        if (iseq + 1 == nseq)
                        {
                            int jpos = ipos[iseq];
                            var tmpnum = new StringBuilder();
                            int jj = 7;
                            int kk = 7;
                            foreach (char c in tmp)
                            {
                                jj++;
                                if (c != '-' && c != ' ')
                                {
                                    kk = jj;
                                    jpos += increment;
                                    if (jpos % 10 == 0)
                                    {
                                        tmpnum.Append(Right(jpos, jj));
                                        jj = 0;
                                        kk = 0;
                                        num[iseq] = true;
                                    }
                                }
                            }

                            if (lastline && !num[iseq])
                            {
                                tmpnum.Append(Right(jpos, kk));
                                jj -= kk;
                            }

                            if (jj != 0)
                                tmpnum.Append(' ', jj);
                            o.Append(tmpnum).Append('\n');
                        }

                        ipos[iseq] += increment > 0 ? icnt : -icnt;
                    }
                }

                o.Append('\n');
            }
        }
        else
        {
            for (int iseq = 0; iseq < nseq; iseq++)
            {
                string seq = d.Row[iseq];
                string tmp = seq.Replace('.', '-');
                int icnt = tmp.Length - tmp.Count(c => c == '-') - tmp.Count(c => c == ' ');
                if (markx == 3)
                {
                    o.Append('>').Append(SeqName(d.Seq[iseq])).Append(" ..\n");
                }
                else
                {
                    o.Append('>').Append(SeqName(d.Seq[iseq])).Append(" ..\n");
                    o.Append("; sq_len: ").Append(d.Len[iseq]).Append('\n');
                    o.Append(IsNucSeq(d.Seq[iseq], d.Text[iseq]) ? "; sq_type: D\n" : "; sq_type: p\n");
                    o.Append("; al_start: ").Append(d.Offset[iseq] + d.Start[iseq]).Append('\n');
                    o.Append("; al_stop: ").Append(d.Offset[iseq] + d.Start[iseq] + icnt - 1).Append('\n');
                    o.Append("; al_display_start: ").Append(d.Offset[iseq] + d.Start[iseq]).Append('\n');
                }

                for (int j = 0; j < ilen; j += iwidth)
                {
                    int jend = Math.Min(ilen - 1, j + iwidth - 1);
                    string part = seq.Substring(j, jend - j + 1);
                    if (part.Length > 0)
                        o.Append(part).Append('\n');
                }
            }
        }
    }

    // --------------------------------------------------- match / score / sam ----

    private void WriteMatch(List<Pair> data)
    {
        WriteHeader(data[0]);
        foreach (var d in data)
        {
            int len0 = d.End[0] - d.Start[0] + 1;
            char fwd0 = d.Rev[0] ? '-' : '+';
            char fwd1 = d.Rev[1] ? '-' : '+';
            int endgaps = d.GapEnd(0) + d.GapEnd(1);
            int begingaps = d.GapBegin(0) + d.GapBegin(1);
            string n1 = Left(SeqName(d.Seq[0]), 15);
            string n2 = Left(SecondName(d.Seq[0], d.Seq[1]), 15);
            if (_o.Global)
            {
                len0 = len0 - endgaps - begingaps;
                _out.Append(Right(len0, 6)).Append(' ').Append(n1).Append(' ').Append(fwd0).Append(' ')
                    .Append(Right(d.SeqBegin(0) + d.GapBegin(1), 8)).Append("..").Append(Left((d.SeqEnd(0) - endgaps - d.GapBegin(0)).ToString(CultureInfo.InvariantCulture), 8))
                    .Append(' ').Append(n2).Append(' ').Append(fwd1).Append(' ')
                    .Append(Right(d.SeqBegin(1) + d.GapBegin(0), 8)).Append("..").Append(d.SeqEnd(1) - endgaps - d.GapBegin(1)).Append('\n');
            }
            else
            {
                _out.Append(Right(len0, 6)).Append(' ').Append(n1).Append(' ').Append(fwd0).Append(' ')
                    .Append(Right(d.SeqBegin(0), 8)).Append("..").Append(Left(d.SeqEnd(0).ToString(CultureInfo.InvariantCulture), 8))
                    .Append(' ').Append(n2).Append(' ').Append(fwd1).Append(' ')
                    .Append(Right(d.SeqBegin(1), 8)).Append("..").Append(d.SeqEnd(1)).Append('\n');
            }
        }
    }

    private void WriteScore(List<Pair> data)
    {
        foreach (var d in data)
        {
            string n1 = SeqName(d.Seq[0]);
            string n2 = SecondName(d.Seq[0], d.Seq[1]);
            if (d.ScoreText.Length > 0)
                _out.Append(n1).Append(' ').Append(n2).Append(' ').Append(d.LenAli).Append(" (").Append(d.ScoreText).Append(")\n");
            else
                _out.Append(n1).Append(' ').Append(n2).Append(' ').Append(d.LenAli).Append('\n');
        }
    }

    private uint _samFlag;

    private void WriteSam(List<Pair> data)
    {
        if (_count++ == 0)
        {
            _out.Append("@HD\tVN:1.3\n");
            _out.Append("@PG\tID:").Append(_o.Program).Append("\tVN:").Append(_o.ProgramVersion).Append("\tCL:").Append(string.Join(' ', _o.CommandLine).Replace('\n', ' ')).Append('\n');
        }

        foreach (var d in data)
        {
            int reference = _o.RefSeq;
            int refpos = d.SeqBegin(reference) + 1 - d.Increment(reference);
            int iseq = 1 - reference;
            if (d.Rev[iseq])
                _samFlag |= 0x0010;
            int qrystart, qryend, refstart;
            if (_o.Global || _o.SeqExternal)
            {
                qrystart = d.SeqBegin(iseq) - d.Increment(iseq);
                qryend = d.SeqEnd(iseq);
                refstart = refpos - 1;
            }
            else
            {
                qrystart = 0;
                qryend = d.LenAli;
                refstart = 0;
            }

            var mseq = new StringBuilder();
            var cigar = new StringBuilder();
            int mism = Cigar(d, iseq, reference, qrystart, qryend, refstart, mseq, cigar, _o.SeqExternal);
            _out.Append(SeqName(d.Seq[iseq])).Append('\t').Append(_samFlag).Append('\t').Append(SecondName(d.Seq[iseq], d.Seq[reference])).Append('\t').Append(refpos).Append('\t').Append(255).Append('\t')
                .Append(cigar).Append("\t*\t0\t0\t").Append(mseq).Append("\t*\tAS:i:").Append(d.ScoreText.Length == 0 && _o.UnsetStrings ? "<null>" : d.ScoreText).Append("\tNM:i:").Append(mism).Append('\n');
        }
    }

    // alignCigar (ajalign.c), including its run-length quirks (the I/D counters of the "gap" branches)
    private static int Cigar(Pair d, int qi, int ri, int qstart, int qend, int rstart, StringBuilder qseq, StringBuilder cigar, bool external)
    {
        string q = d.Text[qi];
        string r = d.Text[ri];
        int m = 0, ins = 0, del = 0, mism = 0;
        int qseqlen = q.Length;
        // the sequences of the alignment are strings of the library: their memory is a multiple of 32 bytes (the text and its NUL, rounded up); the loop reads one character of each per position of the range
        // (the range is counted in the residues of the whole sequence, the strings are the cut sequences with gaps), and a read beyond the memory is an invalid read of the reference program
        if (qend > qstart && (qend - 1 >= (q.Length + 1 + 31) / 32 * 32 || rstart + (qend - qstart) - 1 >= (r.Length + 1 + 31) / 32 * 32))
            throw new InvalidOperationException("alignCigar reads a sequence beyond the end of its memory (the range of the query is longer than the aligned text): the reference program has no defined result.");
        int qoffset = external ? qstart : d.Offset[qi];
        int qoffend = external ? qend : d.Offend[qi];
        if (d.Rev[qi] && qoffend > 0)
            cigar.Append(qoffend).Append('H');
        else if (qoffset > 0)
            cigar.Append(qoffset).Append('H');
        for (; qstart < qend; qstart++, rstart++)
        {
            char qc = qstart < q.Length ? q[qstart] : '\0';
            char rc = rstart < r.Length ? r[rstart] : '\0';
            if (GapChars.Contains(qc) || qc == '\0')
            {
                del++;
                if (m > 0)
                {
                    cigar.Append(m).Append('M');
                    m = 0;
                }

                if (ins > 0)
                {
                    cigar.Append(del).Append('I');
                    ins = 0;
                }
            }
            else if (GapChars.Contains(rc) || rc == '\0')
            {
                ins++;
                if (m > 0)
                {
                    cigar.Append(m).Append('M');
                    m = 0;
                }

                if (del > 0)
                {
                    cigar.Append(ins).Append('D');
                    del = 0;
                }

                qseq.Append(qc);
            }
            else
            {
                m++;
                qseq.Append(qc);
                if (char.ToUpperInvariant(qc) != char.ToUpperInvariant(rc))
                    mism++;
                if (del > 0)
                {
                    cigar.Append(del).Append('D');
                    del = 0;
                }

                if (ins > 0)
                {
                    cigar.Append(ins).Append('I');
                    ins = 0;
                }
            }
        }

        if (m > 0)
            cigar.Append(m).Append('M');
        else if (del > 0)
            cigar.Append(del).Append('D');
        else if (ins > 0)
            cigar.Append(ins).Append('I');
        if (d.Rev[qi] && qend > qseqlen)
            cigar.Append(qseqlen - qend).Append('H');
        else if (qend < qseqlen)
            cigar.Append(qseqlen - qend).Append('H');
        return mism;
    }

    private void WriteTCoffee(List<Pair> data)
    {
        _seqOnly = true;
        var first = data[0];
        int nseq = first.Row.Length;
        _out.Append(nseq).Append('\n');
        for (int i = 0; i < nseq; i++)
        {
            string ungapped = first.Text[i].Replace(" ", "").Replace("-", "");
            _out.Append(SeqName(first.Seq[i])).Append(' ').Append(ungapped.Length).Append(' ').Append(ungapped).Append('\n');
        }

        foreach (var d in data)
        {
            // alignConsStats is not called by this writer: NumId is what the program stored (stretcher) or 0 (needle, water, aligncopy)
            int pidentity = _o.StatisticsSetByProgram ? (int)(0.5 + (100.0 * ((float)d.NumId / d.LenAli))) : 0;
            // the program prints %S of a string it never set (aligncopy: no score, matrix or gap penalties) as <null>
            string matrix = PrintedMatrixName();
            bool unset = nseq > 2 || _o.UnsetStrings;
            _out.Append("! score=").Append(d.ScoreText.Length == 0 && unset ? "<null>" : d.ScoreText).Append('\n');
            _out.Append("! matrix=").Append(matrix.Length == 0 && unset ? "<null>" : matrix).Append('\n');
            _out.Append("! gapopen=").Append(_o.GapPenalty is null && unset ? "<null>" : ScoreString(_o.GapPenalty ?? 0, _o.IntegerScores)).Append(" gapext=").Append(_o.ExtendPenalty is null && unset ? "<null>" : ScoreString(_o.ExtendPenalty ?? 0, _o.IntegerScores)).Append('\n');
            for (int s1 = 0; s1 < nseq - 1; s1++)
            {
                for (int s2 = s1 + 1; s2 < nseq; s2++)
                {
                    _out.Append('#').Append(s1 + 1).Append(' ').Append(s2 + 1).Append('\n');
                    int n1 = 1, n2 = 1;
                    string r1 = first.Seq[s1].Raw ?? first.Text[s1], r2 = first.Seq[s2].Raw ?? first.Text[s2];
                    for (int i = 0; i < d.LenAli; i++)
                    {
                        if (r1[i] >= 'A' && r2[i] >= 'A')
                            _out.Append(n1).Append(' ').Append(n2).Append(' ').Append(pidentity).Append(" 1 0\n");
                        if (r1[i] >= 'A')
                            n1++;
                        if (r2[i] >= 'A')
                            n2++;
                    }
                }
            }
        }

        _out.Append("! SEQ_1_TO_N\n");
    }

    // ------------------------------------------------------ seqout formats ----

    private static string GapS(string s) => s.Replace(' ', '-').Replace('.', '-').Replace('~', '-');

    private static string MaskIdent(string s, string first, char mask)
    {
        var c = s.ToCharArray();
        for (int i = 0; i < Math.Min(c.Length, first.Length); i++)
            if (c[i] == first[i])
                c[i] = mask;
        return new string(c);
    }

    private static string FmtBlock(string s, int len)
    {
        var sb = new StringBuilder();
        for (int i = 0; i < s.Length; i++)
        {
            if (i > 0 && i % len == 0)
                sb.Append(' ');
            sb.Append(s[i]);
        }

        return sb.ToString();
    }

    private void WriteSeqFormat(IReadOnlyList<EmbossAlignedSequence> rows)
    {
        if (rows.Count == 0)
            return;
        // the sequence output the alignment is written through: seqWriteListAppend gives a row without a name ajSeqSetNameMulti(row, outseq->Entryname), and seqClone has set the Entryname of the output to that of the last
        // row before it that had one (the name the reader gave it): the row takes THAT name the first time (count 0) and NAME_002, NAME_003 ... after, a row with no such predecessor is called EMBOSS_001, EMBOSS_002 ...
        // (the count is the static of ajSeqSetNameMulti, one for the run and shared with the readers, for the set formats; fasta and a2m go through ajSeqoutSetNameDefaultS and its count). Every alignment is written through a new sequence output, whose Entryname starts empty. Only the programs whose alignment points to the sequences they read
        // (ajAlignSetExternal: wordmatch, seqmatchall) show it: the copy of a sequence an ordinary alignment keeps has lost its Entryname (measured: needle, water and wordfinder write EMBOSS_001 there).
        if (rows.Any(r => r.Name.Length == 0))
        {
            string entry = "";
            var named = new List<EmbossAlignedSequence>(rows.Count);
            foreach (var r in rows)
            {
                if (r.Name.Length > 0)
                {
                    entry = r.Name;
                    named.Add(r);
                }
                else
                {
                    // the formats written one sequence at a time (fasta, a2m) name a row through ajSeqoutSetNameDefaultS, the set formats through ajSeqSetNameMulti (the count of the readers)
                    string setname = entry.Length > 0 && _o.SeqExternal ? entry : "";
                    named.Add(r with { Name = _format is EmbossAlignFormat.Fasta or EmbossAlignFormat.A2m ? NameDefault.NextDefault(setname, true) : NameMulti.Next(setname) });
                }
            }

            rows = named;
        }

        switch (_format)
        {
            case EmbossAlignFormat.Fasta:
            case EmbossAlignFormat.A2m:
                foreach (var r in rows)
                {
                    _out.Append('>').Append(r.Name);
                    string acc = r.Sv.Length > 0 ? r.Sv : r.Accession;                       // seqWriteFasta: the version, else the accession
                    if (acc.Length > 0)
                        _out.Append(' ').Append(acc);
                    if (r.Description.Length > 0)
                        _out.Append(' ').Append(r.Description);
                    _out.Append('\n');
                    for (int i = 0; i < r.Row.Length; i += 60)
                        _out.Append(r.Row, i, Math.Min(60, r.Row.Length - i)).Append('\n');
                }

                break;
            case EmbossAlignFormat.Msf: WriteMsf(rows); break;
            case EmbossAlignFormat.Clustal: WriteClustal(rows); break;
            case EmbossAlignFormat.Mega: WriteMega(rows, true); break;
            case EmbossAlignFormat.Meganon: WriteMega(rows, false); break;
            case EmbossAlignFormat.Nexus:
            case EmbossAlignFormat.Paup: WriteNexus(rows, true); break;
            case EmbossAlignFormat.Nexusnon:
            case EmbossAlignFormat.Paupnon: WriteNexus(rows, false); break;
            case EmbossAlignFormat.Phylip: WritePhylip(rows, true); break;
            case EmbossAlignFormat.Phylipnon: WritePhylip(rows, false); break;
            case EmbossAlignFormat.Selex: WriteSelex(rows); break;
            case EmbossAlignFormat.Treecon:
                _out.Append(rows.Max(r => r.Row.Length)).Append('\n');
                foreach (var r in rows)
                    _out.Append(r.Name).Append('\n').Append(GapS(r.Row)).Append('\n');
                break;
            default:
                throw new ArgumentOutOfRangeException(nameof(rows), _format, "Not a sequence-style format.");
        }
    }

    private static int GcgCheck(string seq)
    {
        long check = 0;
        long count = 0;
        foreach (char c in seq)
        {
            count++;
            check += count * char.ToUpperInvariant(c);
            if (count == 57)
                count = 0;
        }

        return (int)(check % 10000);
    }

    // seqGapSL(seq, '.', '~', ilen): every gap character -> '.', the leading and trailing run -> '~', padded to ilen with '~'
    private static string GapLenMsf(string s, int ilen)
    {
        var c = s.Replace(' ', '.').Replace('-', '.').ToCharArray();
        if (c.Length > 0 && GapTest.Contains(c[0]))
            for (int i = 0; i < c.Length && GapTest.Contains(c[i]); i++)
                c[i] = '~';
        if (c.Length > 0 && GapTest.Contains(c[^1]))
            for (int i = c.Length - 1; i > 0 && GapTest.Contains(c[i]); i--)
                c[i] = '~';
        string r = new(c);
        return r.Length < ilen ? r + new string('~', ilen - r.Length) : r;
    }

    // the type of the output sequences (outseq->Type): the one the program declared, else the type of the last sequence written (each write sets it; the MSF and NEXUS writers read it)
    private char? SeqoutType(IReadOnlyList<EmbossAlignedSequence> rows) => _o.SeqoutType ?? (rows.Count > 0 && rows[^1].Type.Length > 0 ? rows[^1].Type[0] : null);

    private void WriteMsf(IReadOnlyList<EmbossAlignedSequence> rows)
    {
        int ilen = rows.Max(r => r.Row.Length);
        int maxnamelen = Math.Max(10, rows.Max(r => r.Name.Length));
        var seqs = rows.Select(r => GapLenMsf(r.Row, ilen)).ToArray();
        int checktot = 0;
        foreach (var s in seqs)
        {
            checktot += GcgCheck(s);
            checktot %= 10000;
        }

        bool prot = SeqoutType(rows) is { } t ? t == 'P' : !IsNuc(seqs[0]) && IsProt(seqs[0]);
        var o = _out;
        if (prot)
        {
            o.Append("!!AA_MULTIPLE_ALIGNMENT 1.0\n\n");
            o.Append("  ").Append(_o.ReportFile).Append(" MSF:  ").Append(ilen).Append(" Type: P ").Append(ShortDate()).Append(" CompCheck: ").Append(Right(checktot, 4)).Append(" ..\n\n");
        }
        else
        {
            o.Append("!!NA_MULTIPLE_ALIGNMENT 1.0\n\n");
            o.Append("  ").Append(_o.ReportFile).Append(" MSF: ").Append(ilen).Append(" Type: N ").Append(ShortDate()).Append(" CompCheck: ").Append(Right(checktot, 4)).Append(" ..\n\n");
        }

        for (int i = 0; i < rows.Count; i++)
            o.Append("  Name: ").Append(rows[i].Name.PadRight(maxnamelen)).Append(" Len: ").Append(seqs[i].Length).Append("  Check: ").Append(Right(GcgCheck(seqs[i]), 4)).Append(" Weight: ").Append(Float(rows[i].Weight, 2)).Append('\n');
        o.Append("\n//\n\n");
        for (int ipos = 1; ipos <= ilen; ipos += 50)
        {
            int iend = Math.Min(ilen, ipos + 49);
            string sqbeg = ipos.ToString(CultureInfo.InvariantCulture);
            string sqend = iend.ToString(CultureInfo.InvariantCulture);
            if (iend == ilen)
            {
                uint igap = (uint)(iend - ipos - sqbeg.Length);
                if (igap >= (uint)sqend.Length)
                {
                    int w = (int)igap;
                    o.Append(new string(' ', maxnamelen - 1)).Append(' ').Append(' ').Append(sqbeg).Append(' ').Append(w >= 0 ? sqend.PadLeft(w) : sqend.PadRight(-w)).Append('\n');
                }
                else
                {
                    o.Append("           ").Append(sqbeg).Append('\n');
                }
            }
            else
            {
                o.Append("           ").Append(sqbeg.PadRight(25)).Append(sqend.PadLeft(25)).Append('\n');
            }

            for (int i = 0; i < rows.Count; i++)
                o.Append(rows[i].Name.PadRight(maxnamelen)).Append(' ').Append(seqs[i], ipos - 1, iend - ipos + 1).Append('\n');
            o.Append('\n');
        }
    }

    private void WriteClustal(IReadOnlyList<EmbossAlignedSequence> rows)
    {
        int ilen = rows.Max(r => r.Row.Length);
        var seqs = rows.Select(r => GapS(r.Row).PadRight(ilen, '-')).ToArray();
        _out.Append("CLUSTAL W (1.83) multiple sequence alignment\n");
        _out.Append("\n\n");
        int iwidth = 60;
        for (int ipos = 1; ipos <= ilen; ipos += 60)
        {
            int iend = ipos + 60 - 1;
            if (iend > ilen)
            {
                iend = ilen;
                iwidth = ilen - ipos + 1;
            }

            for (int i = 0; i < rows.Count; i++)
                _out.Append(Left(rows[i].Name, 15)).Append(' ').Append(seqs[i], ipos - 1, iend - ipos + 1).Append('\n');
            _out.Append(new string(' ', 15)).Append(' ').Append(new string(' ', iwidth)).Append('\n');
            if (iend < ilen)
                _out.Append('\n');
        }
    }

    private void WriteMega(IReadOnlyList<EmbossAlignedSequence> rows, bool interleaved)
    {
        int isize = rows.Count;
        int ilen = 0;
        bool onedesc = true;
        int namewidth = rows[0].Name.Length;
        if (isize == 1)
        {
            onedesc = false;
        }
        else
        {
            ilen = rows[0].Row.Length;
            if (rows[0].Description.Length == 0)
                onedesc = false;
            for (int i = 1; i < isize; i++)
            {
                namewidth = Math.Max(namewidth, rows[i].Name.Length);
                ilen = Math.Max(ilen, rows[i].Row.Length);
                if (onedesc && rows[i].Description != rows[0].Description)
                    onedesc = false;
            }
        }

        if (namewidth > 40)
            namewidth = 40;
        if (!interleaved)
        {
            for (int i = 0; i < isize; i++)
            {
                ilen = Math.Max(ilen, rows[i].Row.Length);
                if (rows[i].Description != rows[0].Description)
                    onedesc = false;
            }
        }

        // ajSeqIsProt(first sequence): a typed sequence (seqret types every sequence by its own residues) is protein unless it is a nucleotide sequence; an untyped one only needs protein-compatible symbols
        bool prot;
        if (rows[0].Type.Length > 0)
            prot = rows[0].Type[0] == 'P';                                       // ajSeqIsProt: the type of the sequence when it has one
        else
            prot = SeqoutType(rows).HasValue ? !IsNuc(rows[0].Row) && IsProt(rows[0].Row) : IsProt(rows[0].Row);
        var o = _out;
        o.Append("#mega\n");
        o.Append(onedesc ? "!Title: " + rows[0].Description + ";\n" : "!Title: Written by EMBOSS " + ShortDate() + ";\n");
        o.Append("!Format\n");
        o.Append(prot ? "    DataType=Protein" : "    DataType=Nucleotide").Append(interleaved ? " DataFormat=Interleaved\n" : "\n");
        o.Append("    Identical=. Indel=- Missing=?\n");
        if (!prot)
            o.Append("    CodeTable=Standard\n");
        o.Append("    ;\n\n");
        string first = GapS(rows[0].Row);
        if (interleaved)
        {
            o.Append('\n').Append('\n');
            for (int ipos = 1; ipos <= ilen; ipos += 50)
            {
                int iend = Math.Min(ilen, ipos + 49);
                string firstPart = Slice(first, ipos - 1, iend - 1);
                o.Append('\n');
                for (int i = 0; i < isize; i++)
                {
                    string sseq = GapS(Slice(rows[i].Row, ipos - 1, iend - 1));
                    if (i > 0)
                        sseq = MaskIdent(sseq, firstPart, '.');
                    if (!onedesc && ipos == 1 && rows[i].Description.Length > 0)
                        o.Append('[').Append(rows[i].Description).Append("]\n");
                    o.Append('#').Append(Left(rows[i].Name, namewidth)).Append(' ').Append(sseq).Append('\n');
                }
            }

            o.Append('\n');
        }
        else
        {
            for (int i = 0; i < isize; i++)
            {
                string sseq = GapS(rows[i].Row);
                if (i > 0)
                    sseq = MaskIdent(sseq, first, '.');
                if (!onedesc && rows[i].Description.Length > 0)
                    o.Append('[').Append(rows[i].Description).Append("]\n");
                o.Append('#').Append(Left(rows[i].Name, namewidth)).Append('\n').Append(sseq).Append('\n');
            }
        }
    }

    // ajStrAssignSubS clamps the range into the string: a start behind the end yields the last character
    private static string Slice(string s, int from, int to)
    {
        if (from >= s.Length)
            return s.Length > 0 ? s[^1..] : "";
        return s.Substring(from, Math.Min(to, s.Length - 1) - from + 1);
    }

    private void WriteNexus(IReadOnlyList<EmbossAlignedSequence> rows, bool interleaved)
    {
        int isize = rows.Count;
        int ilen = rows.Max(r => r.Row.Length);
        var o = _out;
        o.Append("#NEXUS\n");
        o.Append("[TITLE: Written by EMBOSS ").Append(ShortDate()).Append("]\n\n");
        o.Append("begin data;\n");
        o.Append("dimensions ntax=").Append(isize).Append(" nchar=").Append(ilen).Append(";\n");
        string datatype = SeqoutType(rows) == 'P' ? "datatype=protein missing=X" : "datatype=DNA missing=N";
        o.Append(interleaved ? "format interleave " : "format ").Append(datatype).Append(" gap=-;\n");
        o.Append('\n');
        o.Append("matrix\n");
        if (interleaved)
        {
            var seqs = rows.Select(r => r.Row.PadRight(ilen, '-')).ToArray();
            for (int ipos = 1; ipos <= ilen; ipos += 50)
            {
                int iend = Math.Min(ilen, ipos + 49);
                if (ipos > 1)
                    o.Append('\n');
                for (int i = 0; i < isize; i++)
                    o.Append(Left(rows[i].Name, 20)).Append(' ').Append(GapS(seqs[i].Substring(ipos - 1, iend - ipos + 1))).Append('\n');
            }
        }
        else
        {
            for (int i = 0; i < isize; i++)
                o.Append(rows[i].Name).Append('\n').Append(GapS(rows[i].Row)).Append('\n');
        }

        o.Append(";\n\n");
        o.Append("end;\n");
        o.Append("begin assumptions;\n");
        o.Append("options deftype=unord;\n");
        o.Append("end;\n");
    }

    private void WritePhylip(IReadOnlyList<EmbossAlignedSequence> rows, bool interleaved)
    {
        int isize = rows.Count;
        int ilen = rows.Max(r => r.Row.Length);
        var o = _out;
        o.Append(interleaved ? " " : "").Append(isize).Append(' ').Append(ilen).Append('\n');
        var seqs = rows.Select(r => r.Row.PadRight(ilen, '-')).ToArray();
        if (interleaved)
        {
            for (int ipos = 1; ipos <= ilen; ipos += 50)
            {
                int iend = Math.Min(ilen, ipos + 49);
                for (int i = 0; i < isize; i++)
                {
                    string sseq = FmtBlock(GapS(seqs[i].Substring(ipos - 1, iend - ipos + 1)), 10);
                    if (ipos == 1)
                        o.Append(Left(rows[i].Name, 10)).Append(sseq).Append('\n');
                    else
                        o.Append(new string(' ', 10)).Append(sseq).Append('\n');
                }

                if (iend < ilen)
                    o.Append('\n');
            }
        }
        else
        {
            int iend = 0;
            for (int n = 0; n < isize; n++)
            {
                for (int ipos = 1; ipos <= ilen; ipos += 50)
                {
                    iend = Math.Min(ilen, ipos + 49);
                    string sseq = FmtBlock(GapS(seqs[n].Substring(ipos - 1, iend - ipos + 1)), 10);
                    if (ipos == 1)
                        o.Append(Left(rows[n].Name, 10)).Append(sseq).Append('\n');
                    else
                        o.Append(new string(' ', 10)).Append(sseq).Append('\n');
                }

                if (iend < ilen)
                    o.Append('\n');
            }
        }
    }

    private void WriteSelex(IReadOnlyList<EmbossAlignedSequence> rows)
    {
        int n = rows.Count;
        int nlen = rows.Max(r => r.Name.Length);
        int slen = rows.Max(r => r.Row.Length);
        int len = rows[n - 1].Row.Length;     // EMBOSS reuses 'len' (the length of the LAST sequence) as the line-end test
        var names = rows.Select(r => r.Name.PadRight(nlen)).ToArray();
        var aseqs = rows.Select(r => r.Row.PadRight(slen)).ToArray();
        for (int i = 0; i < n; i++)
        {
            _out.Append("#=SQ ").Append(names[i]).Append(' ').Append(Float(rows[i].Weight, 2)).Append(" - - 0..0:0 ");
            _out.Append(rows[i].Description.Length > 0 ? rows[i].Description + "\n" : "-\n");
        }

        _out.Append('\n');
        for (int i = 0; i < slen; i += 50)
        {
            for (int j = 0; j < n; j++)
            {
                string p = aseqs[j][i..];
                if (i + 50 >= len)
                    _out.Append(names[j]).Append(' ').Append(p).Append('\n');
                else
                    _out.Append(names[j]).Append(' ').Append(Left(p, 50)).Append('\n');
            }

            if (i + 50 < len)
                _out.Append('\n');
        }
    }

    /// <summary>The EMBOSS <c>alignSim</c> pair markup of two aligned rows (<c>|</c> identity, <c>:</c> similar, <c>.</c> mismatch, blank), the line the EMBOSS <c>pair</c> / <c>simple</c> / <c>srspair</c> formats print between the rows.</summary>
    internal static string ColumnMarks(string row1, string row2, SubstitutionMatrix matrix)
    {
        var classify = SequenceAligner.MatrixClassifier(matrix);
        var sb = new StringBuilder(row1.Length);
        for (int i = 0; i < row1.Length; i++)
        {
            char c1 = row1[i];
            char c2 = row2[i];
            char mark = c1 == SequenceAligner.GapChar || c2 == SequenceAligner.GapChar ? SequenceAligner.GapMark : classify(char.ToUpperInvariant(c1), char.ToUpperInvariant(c2)).Mark;
            // the line is made from the consensus character (alignConsStats: the upper case residue of the first row, lower case when only similar): a column whose residue is no letter ('*' of a stop) has none, so it is marked as a gap
            if ((mark == SequenceAligner.IdentityMark || mark == SequenceAligner.SimilarityMark) && !char.IsAsciiLetter(c1))
                mark = SequenceAligner.GapMark;
            sb.Append(mark);
        }

        return sb.ToString();
    }
}
