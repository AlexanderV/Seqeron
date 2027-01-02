using System.Globalization;
using System.Numerics;
using System.Text;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Chromosome;

// MUMmer 4.0.1 show-coords and show-aligns for nucmer and promer delta files. Sources opened as text (raw.githubusercontent.com, tag v4.0.1,
// nothing built or run): src/tigr/show-coords.cc (option parsing and the -b/-B/-c/-d/-g/-G/-H/-I/-k/-l/-L/-o/-q/-r/-T/-w behaviour,
// parseDelta, simplifyAlignments, flagLAS, annotateOverlaps, generateWarnings, printBtab/printHuman/printTabular), src/tigr/show-aligns.cc
// (option parsing, parseDelta, printAlignments, ColoredBuffer, print_markers, toFwd, find_sequence), src/tigr/delta.cc (DeltaAlignment_t::read:
// idy/sim/stp; DeltaReader_t), src/tigr/tigrinc.cc (Complement, Reverse_Complement), src/tigr/translate.cc (Translate_DNA),
// include/mummer/sw_alignscore.hh (MATCH_SCORE). The delta writers (FormatDelta, FormatPromerDelta) and PromerTranslate / the promer matrices are reused.

public static partial class GenomeAssemblyAnalyzer
{
    #region delta file model and reader

    /// <summary>One alignment of a delta file (<c>DeltaAlignment_t</c>) with the statistics <c>DeltaAlignment_t::read</c> derives.</summary>
    /// <param name="ReferenceStart">Column 1 (<c>sR</c>); on a reverse frame the larger coordinate.</param>
    /// <param name="ReferenceEnd">Column 2 (<c>eR</c>).</param>
    /// <param name="QueryStart">Column 3 (<c>sQ</c>).</param>
    /// <param name="QueryEnd">Column 4 (<c>eQ</c>).</param>
    /// <param name="Errors">Column 5 (<c>idyc</c>).</param>
    /// <param name="SimilarityErrors">Column 6 (<c>simc</c>).</param>
    /// <param name="NonAlphas">Column 7 (<c>stpc</c>).</param>
    /// <param name="Delta">Delta values without the terminating 0.</param>
    /// <param name="Identity"><c>idy</c>, percent (float).</param>
    /// <param name="Similarity"><c>sim</c>, percent (float).</param>
    /// <param name="Stop"><c>stp</c>, percent (float).</param>
    public sealed record DeltaFileAlignment(
        long ReferenceStart, long ReferenceEnd, long QueryStart, long QueryEnd,
        long Errors, long SimilarityErrors, long NonAlphas, IReadOnlyList<long> Delta,
        float Identity, float Similarity, float Stop);

    /// <summary>One <c>&gt;ref query lenR lenQ</c> record of a delta file with its alignments.</summary>
    public sealed record DeltaFileRecord(string Reference, string Query, long ReferenceLength, long QueryLength, IReadOnlyList<DeltaFileAlignment> Alignments);

    /// <summary>A parsed delta file (<c>DeltaReader_t</c>): the two path tokens, the data type (<c>NUCMER</c> or <c>PROMER</c>) and the records.</summary>
    public sealed record DeltaFile(string ReferencePath, string QueryPath, string DataType, IReadOnlyList<DeltaFileRecord> Records)
    {
        /// <summary>true for a <c>PROMER</c> delta file.</summary>
        public bool IsPromer => DataType == "PROMER";
    }

    /// <summary>
    /// <c>DeltaReader_t</c> / <c>DeltaAlignment_t::read</c>: whitespace tokens, three header tokens (reference path, query path, <c>NUCMER</c> or
    /// <c>PROMER</c>), everything up to the first <c>&gt;</c> ignored, then records (<c>&gt;idR idQ lenR lenQ</c>) with alignments (seven numbers, then deltas
    /// up to the terminating 0). <c>idy = (total − idyc)/total·100</c> with <c>total = |eR − sR| + 1</c> (÷3 for PROMER, +1 per negative delta), float
    /// arithmetic; <c>sim</c> likewise with <c>simc</c>; <c>stp = stpc/(2·total)·100</c>.
    /// </summary>
    /// <param name="text">Delta file text.</param>
    /// <returns>The parsed file.</returns>
    /// <exception cref="FormatException">Malformed header, record or alignment (MUMmer sets the stream fail bit).</exception>
    public static DeltaFile ParseDeltaFile(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var tokens = text.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
        int p = 0;
        string Next() => p < tokens.Length ? tokens[p++] : throw new FormatException("Unexpected end of the delta file.");
        long NextLong() => long.TryParse(Next(), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out long v) ? v : throw new FormatException($"Number expected near token {p}.");
        string refPath = Next(), qryPath = Next(), type = Next();
        if (type != "NUCMER" && type != "PROMER")
            throw new FormatException($"Delta data type must be NUCMER or PROMER, got '{type}'.");
        bool promer = type == "PROMER";
        // DeltaReader_t::open: "Advance to first record header" - every character before the first '>' is skipped.
        while (p < tokens.Length && tokens[p][0] != '>')
            p++;
        var records = new List<DeltaFileRecord>();
        while (p < tokens.Length)
        {
            string head = Next();
            string idR = head.Length > 1 ? head[1..] : Next();
            string idQ = Next();
            long lenR = NextLong(), lenQ = NextLong();
            if (lenR <= 0 || lenQ <= 0)
                throw new FormatException("Sequence lengths of a delta record must be positive.");
            var aligns = new List<DeltaFileAlignment>();
            while (p < tokens.Length && tokens[p][0] != '>')
            {
                long sR = NextLong(), eR = NextLong(), sQ = NextLong(), eQ = NextLong(), idyc = NextLong(), simc = NextLong(), stpc = NextLong();
                if (sR <= 0 || eR <= 0 || sQ <= 0 || eQ <= 0 || idyc < 0 || simc < 0 || stpc < 0)
                    throw new FormatException("Alignment header of a delta record has a non-positive coordinate or a negative count.");
                float total = (float)(Math.Abs(eR - sR) + 1.0);
                if (promer)
                    total = (float)((double)total / 3.0);
                var deltas = new List<long>();
                while (true)
                {
                    long d = NextLong();
                    if (d == 0)
                        break;
                    if (d < 0)
                        total += 1f;
                    deltas.Add(d);
                }

                float qi = (total - (float)idyc) / total, qs = (total - (float)simc) / total;
                float idy = (float)((double)qi * 100.0), sim = (float)((double)qs * 100.0);
                float stp = (float)((double)(float)stpc / ((double)total * 2.0) * 100.0);
                aligns.Add(new DeltaFileAlignment(sR, eR, sQ, eQ, idyc, simc, stpc, deltas, idy, sim, stp));
            }

            records.Add(new DeltaFileRecord(idR, idQ, lenR, lenQ, aligns));
        }

        return new DeltaFile(refPath, qryPath, type, records);
    }

    #endregion

    #region show-coords

    /// <summary>
    /// <c>show-coords</c> options. Letters are the command-line switches of <c>show-coords.cc</c> (<c>getopt "bkBdhTHqrgGclowI:L:"</c>).
    /// </summary>
    public sealed record ShowCoordsOptions
    {
        /// <summary><c>-b</c>: merge overlapping alignments regardless of strand or frame, no identity columns.</summary>
        public bool Brief { get; init; }
        /// <summary><c>-B</c>: btab output.</summary>
        public bool Btab { get; init; }
        /// <summary><c>-c</c>: coverage columns.</summary>
        public bool Coverage { get; init; }
        /// <summary><c>-d</c>: frame columns (always on for PROMER).</summary>
        public bool Direction { get; init; }
        /// <summary>true = <c>-H</c>: no header.</summary>
        public bool NoHeader { get; init; }
        /// <summary><c>-I</c>: minimum percent identity (stored as a float, [0, 100]).</summary>
        public double MinIdentity { get; init; }
        /// <summary><c>-k</c>: knock out alignments overlapping another frame by more than 50 % (PROMER only).</summary>
        public bool Knockout { get; init; }
        /// <summary><c>-l</c>: sequence length columns.</summary>
        public bool SequenceLengths { get; init; }
        /// <summary><c>-L</c>: minimum alignment length (both sequences, ≥ 0).</summary>
        public long MinLength { get; init; }
        /// <summary><c>-o</c>: annotate overlaps (<c>[IDENTITY] [CONTAINED] [CONTAINS] [BEGIN] [END]</c>).</summary>
        public bool AnnotateOverlaps { get; init; }
        /// <summary><c>-q</c>: sort by query id and coordinates.</summary>
        public bool SortByQuery { get; init; }
        /// <summary><c>-r</c>: sort by reference id and coordinates.</summary>
        public bool SortByReference { get; init; }
        /// <summary><c>-g</c>: deprecated longest-ascending-subset filter (needs <c>-r</c> or <c>-q</c>, else <c>-r</c> is used).</summary>
        public bool Las { get; init; }
        /// <summary><c>-G</c> (hidden): weighted longest ascending subset (implies <c>-g</c>).</summary>
        public bool WeightedLas { get; init; }
        /// <summary><c>-T</c>: tab-delimited output.</summary>
        public bool Tabular { get; init; }
        /// <summary><c>-w</c> (hidden): overlap warnings.</summary>
        public bool ShowWarnings { get; init; }
        /// <summary>Date of the btab line (<c>strftime "%b %d %Y"</c> of the current time in MUMmer); default: today.</summary>
        public string? BtabDate { get; init; }
        /// <summary>Seed of the C library <c>rand()</c> that breaks ties of <c>-g</c>/<c>-G</c> (MUMmer: <c>srand(time(NULL))</c>); glibc generator, default 1.</summary>
        public uint RandomSeed { get; init; } = 1;
        /// <summary>
        /// Extension (not in 4.0.1): print PROMER coordinates in amino acids (<c>(s + 2)/3</c>, <c>e/3</c> of the forward-strand coordinates, the values the
        /// 4.0.1 source computes and the comment describes). 4.0.1 stores them in locals only, so it prints the delta (nucleotide) coordinates: default false.
        /// </summary>
        public bool AminoAcidCoordinates { get; init; }
    }

    /// <summary>One printed <c>show-coords</c> row (reference = sequence A, query = sequence B).</summary>
    public sealed record ShowCoordsRow(
        long ReferenceStart, long ReferenceEnd, long QueryStart, long QueryEnd, long ReferenceSpan, long QuerySpan,
        float Identity, float Similarity, float Stop, long ReferenceLength, long QueryLength, float ReferenceCoverage, float QueryCoverage,
        int ReferenceFrame, int QueryFrame, string Reference, string Query, string Tags);

    /// <summary>Output of <see cref="ShowCoords(string, ShowCoordsOptions?)"/>.</summary>
    /// <param name="Text">The stdout of <c>show-coords</c>.</param>
    /// <param name="Rows">The printed rows in output order.</param>
    /// <param name="Warnings">The stderr warnings, in order.</param>
    public sealed record ShowCoordsResult(string Text, IReadOnlyList<ShowCoordsRow> Rows, IReadOnlyList<string> Warnings);

    private sealed class ScAlign
    {
        public bool IsLas;
        public float Idy, Sim, Stp;
        public int FrameA, FrameB;
        public long SA, EA, SB, EB, SeqLenA, SeqLenB;
        public string IdA = "", IdB = "", Annot = "";
    }

    private sealed class ScLas
    {
        public bool Ori, WPoint;
        public long Score, WScore, From, WFrom;
        public ScAlign Asi = null!;
    }

    private const float ScMinOverlapP = 0.5f, ScMinLengthP = 0.75f, ScMaxOhangP = 0.05f, ScMaxPidyDiff = 0.01f;

    /// <summary><c>show-coords</c> of a delta file text.</summary>
    /// <param name="deltaText">Delta file text (nucmer or promer).</param>
    /// <param name="options">Switches (default: none).</param>
    /// <returns>Output text, rows and warnings.</returns>
    public static ShowCoordsResult ShowCoords(string deltaText, ShowCoordsOptions? options = null) => ShowCoords(ParseDeltaFile(deltaText), options);

    /// <summary><c>show-coords</c> of a parsed delta file.</summary>
    /// <param name="delta">Parsed delta file.</param>
    /// <param name="options">Switches (default: none).</param>
    /// <returns>Output text, rows and warnings.</returns>
    public static ShowCoordsResult ShowCoords(DeltaFile delta, ShowCoordsOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(delta);
        var o = options ?? new ShowCoordsOptions();
        var warn = new List<string>();
        bool brief = o.Brief, btab = o.Btab, cov = o.Coverage, dir = o.Direction, header = !o.NoHeader, knock = o.Knockout, lens = o.SequenceLengths;
        bool annotate = o.AnnotateOverlaps, byQuery = o.SortByQuery, byRef = o.SortByReference, las = o.Las || o.WeightedLas, wlas = o.WeightedLas;
        bool tab = o.Tabular, warnings = o.ShowWarnings;
        if (o.MinIdentity < 0.0 || o.MinIdentity > 100.0)
            throw new ArgumentOutOfRangeException(nameof(options), "Percentages must be within the range [0.0, 100.0].");
        if (o.MinLength < 0)
            throw new ArgumentOutOfRangeException(nameof(options), "Length values must be positive.");
        float idyCutoff = (float)o.MinIdentity;
        if (warnings && annotate)
        {
            warn.Add("WARNING: -o and -w are mutually exclusive, -w ignored");
            warnings = false;
        }

        if (wlas || warnings)
            warn.Add("WARNING: hidden option used, I hope you know what you are doing");
        if (las && !byRef && !byQuery)
        {
            warn.Add("WARNING: -g option requires -r or -q, using -r");
            byRef = true;
        }

        if (btab && (!header || cov || lens || tab || warnings || brief || annotate))
        {
            warn.Add("WARNING: the options -bdHcloTw are all ignored for btab");
            header = false;
            cov = lens = tab = warnings = brief = annotate = false;
        }

        if (brief && (knock || las))
        {
            warn.Add("WARNING: -k and -g have no effect when used with -b, -k and -g ignored");
            knock = false;
            las = false;
        }

        if (byRef && byQuery)
            warn.Add("WARNING: both -r and -q were passed, -q ignored");
        bool annotation = warnings || annotate;
        bool promer = delta.IsPromer;

        var stats = new List<ScAlign>();
        foreach (var rec in delta.Records)
        {
            foreach (var al in rec.Alignments)
            {
                var cur = new ScAlign
                {
                    SeqLenA = rec.ReferenceLength, SeqLenB = rec.QueryLength, IdA = rec.Reference, IdB = rec.Query,
                    SA = al.ReferenceStart, EA = al.ReferenceEnd, SB = al.QueryStart, EB = al.QueryEnd,
                    Idy = al.Identity, Sim = al.Similarity, Stp = al.Stop,
                };
                if (cur.Idy < idyCutoff)
                    continue;
                if ((double)cur.Idy > 99.99 && cur.Idy != 100)
                    cur.Idy = (float)99.99;
                if ((double)cur.Sim > 99.99 && cur.Sim != 100)
                    cur.Sim = (float)99.99;
                if ((double)cur.Stp > 99.99 && cur.Stp != 100)
                    cur.Stp = (float)99.99;
                if ((double)cur.Stp < 0.01 && cur.Stp != 0)
                    cur.Stp = (float)0.01;
                if (Math.Abs(cur.SA - cur.EA) + 1 < o.MinLength || Math.Abs(cur.SB - cur.EB) + 1 < o.MinLength)
                    continue;
                long sA = cur.SA, eA = cur.EA, sB = cur.SB, eB = cur.EB;
                int frameA = 1, frameB = 1;
                if (sA > eA)
                {
                    sA = ScRevC(sA, cur.SeqLenA);
                    eA = ScRevC(eA, cur.SeqLenA);
                    frameA += 3;
                }

                if (sB > eB)
                {
                    sB = ScRevC(sB, cur.SeqLenB);
                    eB = ScRevC(eB, cur.SeqLenB);
                    frameB += 3;
                }

                if (!brief)
                {
                    if (!promer)
                    {
                        if (!(frameA == 1 && (frameB == 1 || frameB == 4)))
                            throw new InvalidDataException("A NUCMER delta alignment must be forward on the reference.");
                    }
                    else
                    {
                        frameA += (int)((sA + 2) % 3);
                        frameB += (int)((sB + 2) % 3);
                        if (o.AminoAcidCoordinates)
                        {
                            cur.SA = (sA + 2) / 3;
                            cur.EA = eA / 3;
                            cur.SB = (sB + 2) / 3;
                            cur.EB = eB / 3;
                        }
                    }
                }

                cur.FrameA = frameA > 3 ? (frameA - 3) * -1 : frameA;
                cur.FrameB = frameB > 3 ? (frameB - 3) * -1 : frameB;
                stats.Add(cur);
            }
        }

        if (knock && !promer)
        {
            warn.Add("WARNING: -k only applies to PROmer data, -k ignored");
            knock = false;
        }

        if (promer)
            dir = true;
        if (brief || knock)
            ScSimplify(stats, brief, knock);
        if (las)
            ScFlagLas(stats, wlas, o.RandomSeed);
        if (byRef)
            LibstdcxxSort.Sort(stats, ScLessRef);
        else if (byQuery)
            LibstdcxxSort.Sort(stats, ScLessQuery);
        if (warnings)
            ScGenerateWarnings(stats);
        if (annotate)
            ScAnnotateOverlaps(stats);

        var rows = new List<ShowCoordsRow>();
        var sb = new StringBuilder();
        string type = promer ? "PROMER" : "NUCMER";
        if (btab)
        {
            string date = o.BtabDate ?? DateTime.Now.ToString("MMM dd yyyy", CultureInfo.InvariantCulture);
            foreach (var s in stats)
            {
                if (s.SA < 0)
                    continue;
                long len = Math.Abs(s.EB - s.SB) + 1;
                sb.Append(s.IdB).Append('\t').Append(date).Append('\t').Append(s.SeqLenB).Append('\t').Append(type).Append('\t').Append(delta.ReferencePath).Append('\t').Append(s.IdA).Append('\t');
                sb.Append(s.SB).Append('\t').Append(s.EB).Append('\t').Append(s.SA).Append('\t').Append(s.EA).Append('\t')
                  .Append(CFixed(s.Idy, 6)).Append('\t').Append(CFixed(s.Sim, 6)).Append('\t').Append(len).Append("\t0\t0\tNULL\t");
                sb.Append(promer ? s.FrameA : 0).Append('\t').Append(s.FrameB < 0 ? "Minus" : "Plus").Append('\t').Append(s.SeqLenA).Append("\t0\t0\n");
                rows.Add(ScRow(s));
            }

            return new ShowCoordsResult(sb.ToString(), rows, warn);
        }

        if (header)
        {
            sb.Append(delta.ReferencePath).Append(' ').Append(delta.QueryPath).Append('\n').Append(type).Append("\n\n");
            if (tab)
            {
                sb.Append("[S1]\t[E1]\t[S2]\t[E2]\t[LEN 1]\t[LEN 2]\t");
                if (!brief)
                {
                    sb.Append("[% IDY]\t");
                    if (promer)
                        sb.Append("[% SIM]\t[% STP]\t");
                }

                if (lens)
                    sb.Append("[LEN R]\t[LEN Q]\t");
                if (cov)
                    sb.Append("[COV R]\t[COV Q]\t");
                if (!brief && dir)
                    sb.Append("[FRM]\t");
                sb.Append("[TAGS]\n");
            }
            else
            {
                static string P8(string x) => x.PadLeft(8);
                sb.Append(P8("[S1]")).Append(' ').Append(P8("[E1]")).Append("  | ").Append(P8("[S2]")).Append(' ').Append(P8("[E2]")).Append("  | ")
                  .Append(P8("[LEN 1]")).Append(' ').Append(P8("[LEN 2]")).Append("  | ");
                if (!brief)
                {
                    sb.Append(P8("[% IDY]")).Append(' ');
                    if (promer)
                        sb.Append(P8("[% SIM]")).Append(' ').Append(P8("[% STP]")).Append(' ');
                    sb.Append(" | ");
                }

                if (lens)
                    sb.Append(P8("[LEN R]")).Append(' ').Append(P8("[LEN Q]")).Append("  | ");
                if (cov)
                    sb.Append(P8("[COV R]")).Append(' ').Append(P8("[COV Q]")).Append("  | ");
                if (!brief && dir)
                    sb.Append("[FRM]".PadLeft(5)).Append("  ");
                sb.Append("[TAGS]\n");
                if (lens)
                    sb.Append('=', 21);
                if (cov)
                    sb.Append('=', 21);
                if (!brief)
                {
                    sb.Append('=', 12);
                    if (dir)
                        sb.Append('=', 7);
                    if (promer)
                        sb.Append('=', 18);
                }

                sb.Append('=', 36 + 37).Append('\n');
            }
        }

        foreach (var s in stats)
        {
            if (s.SA < 0)
                continue;
            var row = ScRow(s);
            rows.Add(row);
            if (tab)
            {
                sb.Append(s.SA).Append('\t').Append(s.EA).Append('\t').Append(s.SB).Append('\t').Append(s.EB).Append('\t').Append(row.ReferenceSpan).Append('\t').Append(row.QuerySpan).Append('\t');
                if (!brief)
                {
                    sb.Append(CFixed(s.Idy, 2)).Append('\t');
                    if (promer)
                        sb.Append(CFixed(s.Sim, 2)).Append('\t').Append(CFixed(s.Stp, 2)).Append('\t');
                }

                if (lens)
                    sb.Append(s.SeqLenA).Append('\t').Append(s.SeqLenB).Append('\t');
                if (cov)
                    sb.Append(CFixed(row.ReferenceCoverage, 2)).Append('\t').Append(CFixed(row.QueryCoverage, 2)).Append('\t');
                if (!brief && dir)
                    sb.Append(s.FrameA).Append('\t').Append(s.FrameB).Append('\t');
                sb.Append(s.IdA).Append('\t').Append(s.IdB);
                if (annotation)
                    sb.Append('\t').Append(s.Annot);
                sb.Append('\n');
            }
            else
            {
                sb.Append(s.SA.ToString(CultureInfo.InvariantCulture).PadLeft(8)).Append(' ').Append(s.EA.ToString(CultureInfo.InvariantCulture).PadLeft(8)).Append("  | ");
                sb.Append(s.SB.ToString(CultureInfo.InvariantCulture).PadLeft(8)).Append(' ').Append(s.EB.ToString(CultureInfo.InvariantCulture).PadLeft(8)).Append("  | ");
                sb.Append(row.ReferenceSpan.ToString(CultureInfo.InvariantCulture).PadLeft(8)).Append(' ').Append(row.QuerySpan.ToString(CultureInfo.InvariantCulture).PadLeft(8)).Append("  | ");
                if (!brief)
                {
                    sb.Append(CFixed(s.Idy, 2).PadLeft(8)).Append(' ');
                    if (promer)
                        sb.Append(CFixed(s.Sim, 2).PadLeft(8)).Append(' ').Append(CFixed(s.Stp, 2).PadLeft(8)).Append(' ');
                    sb.Append(" | ");
                }

                if (lens)
                    sb.Append(s.SeqLenA.ToString(CultureInfo.InvariantCulture).PadLeft(8)).Append(' ').Append(s.SeqLenB.ToString(CultureInfo.InvariantCulture).PadLeft(8)).Append("  | ");
                if (cov)
                    sb.Append(CFixed(row.ReferenceCoverage, 2).PadLeft(8)).Append(' ').Append(CFixed(row.QueryCoverage, 2).PadLeft(8)).Append("  | ");
                if (!brief && dir)
                    sb.Append(s.FrameA.ToString(CultureInfo.InvariantCulture).PadLeft(2)).Append(' ').Append(s.FrameB.ToString(CultureInfo.InvariantCulture).PadLeft(2)).Append("  ");
                sb.Append(s.IdA).Append('\t').Append(s.IdB);
                if (annotation)
                    sb.Append('\t').Append(s.Annot);
                sb.Append('\n');
            }
        }

        return new ShowCoordsResult(sb.ToString(), rows, warn);
    }

    private static ShowCoordsRow ScRow(ScAlign s)
    {
        long len1 = Math.Abs(s.EA - s.SA) + 1, len2 = Math.Abs(s.EB - s.SB) + 1;
        float covA = (float)((double)((float)len1 / (float)s.SeqLenA) * 100.0), covB = (float)((double)((float)len2 / (float)s.SeqLenB) * 100.0);
        return new ShowCoordsRow(s.SA, s.EA, s.SB, s.EB, len1, len2, s.Idy, s.Sim, s.Stp, s.SeqLenA, s.SeqLenB, covA, covB, s.FrameA, s.FrameB, s.IdA, s.IdB, s.Annot);
    }

    private static long ScRevC(long coord, long len)
    {
        if (len - coord + 1 <= 0)
            throw new InvalidDataException("A delta coordinate lies outside its sequence (revC assertion of show-coords).");
        return len - coord + 1;
    }

    private static bool ScLessRef(ScAlign a, ScAlign b)
    {
        int i = string.CompareOrdinal(a.IdA, b.IdA), j = string.CompareOrdinal(a.IdB, b.IdB);
        if (i != 0)
            return i < 0;
        if (a.SA != b.SA)
            return a.SA < b.SA;
        if (j != 0)
            return j < 0;
        return a.SB < b.SB;
    }

    private static bool ScLessQuery(ScAlign a, ScAlign b)
    {
        int i = string.CompareOrdinal(a.IdB, b.IdB), j = string.CompareOrdinal(a.IdA, b.IdA);
        if (i != 0)
            return i < 0;
        if (a.SB != b.SB)
            return a.SB < b.SB;
        if (j != 0)
            return j < 0;
        return a.SA < b.SA;
    }

    private static void ScSwap(ref long a, ref long b) => (a, b) = (b, a);

    /// <summary><c>simplifyAlignments</c>: per (reference, query) group sorted by sA (<c>std::sort</c>), -b merging or -k knock-out; a negative sA marks a removed alignment.</summary>
    private static void ScSimplify(List<ScAlign> stats, bool brief, bool knock)
    {
        int sp = 0;
        while (sp < stats.Count)
        {
            int sep = sp;
            for (; sep < stats.Count; sep++)
            {
                if (stats[sp].IdA != stats[sep].IdA || stats[sp].IdB != stats[sep].IdB)
                    break;
                var e = stats[sep];
                if (e.FrameA < 0)
                    ScSwap(ref e.SA, ref e.EA);
                if (e.FrameB < 0)
                    ScSwap(ref e.SB, ref e.EB);
                if (brief)
                {
                    e.FrameA = 1;
                    e.FrameB = 1;
                }
            }

            var group = stats.GetRange(sp, sep - sp);
            LibstdcxxSort.Sort(group, (x, y) => x.SA < y.SA);
            for (int k = 0; k < group.Count; k++)
                stats[sp + k] = group[k];
            for (; sp < sep; sp++)
            {
                var p = stats[sp];
                if (p.SA < 0)
                    continue;
                for (int si = sp + 1; si < sep; si++)
                {
                    var q = stats[si];
                    if (q.SA > p.EA)
                        break;
                    if (brief)
                    {
                        if (q.SB <= p.EB && q.EB >= p.SB)
                        {
                            p.SA = Math.Min(p.SA, q.SA);
                            p.SB = Math.Min(p.SB, q.SB);
                            p.EA = Math.Max(p.EA, q.EA);
                            p.EB = Math.Max(p.EB, q.EB);
                            q.SA *= -1;
                        }
                    }
                    else if (knock)
                    {
                        if ((long)(p.FrameA * p.FrameB) * (q.FrameA * q.FrameB) < 0)
                            continue;
                        long lenA = p.EA - p.SA + 1, lenAi = q.EA - q.SA + 1, lenB = p.EB - p.SB + 1, lenBi = q.EB - q.SB + 1;
                        long olapA = p.EA - q.SA + 1, olapB = p.EB - p.SB + 1;
                        long tmp = p.EB - q.EB;
                        if (tmp > 0)
                            olapB -= tmp;
                        tmp = q.SB - p.SB;
                        if (tmp > 0)
                            olapB -= tmp;
                        if ((float)olapA / (float)(lenA < lenAi ? lenA : lenAi) >= ScMinOverlapP &&
                            (float)olapB / (float)(lenB < lenBi ? lenB : lenBi) >= ScMinOverlapP)
                        {
                            if (p.Sim > q.Sim && (float)lenA / (float)lenAi >= ScMinLengthP && (float)lenB / (float)lenBi >= ScMinLengthP)
                                q.SA *= -1;
                            else
                            {
                                p.SA *= -1;
                                break;
                            }
                        }
                    }
                }

                if (p.SA > 0 && p.FrameA < 0)
                    ScSwap(ref p.SA, ref p.EA);
                if (p.SA > 0 && p.FrameB < 0)
                    ScSwap(ref p.SB, ref p.EB);
            }
        }
    }

    /// <summary><c>flagLAS</c> (-g / -G): longest ascending subset of every (reference, query) group; ties of the best score are broken with <c>rand()</c>.</summary>
    private static void ScFlagLas(List<ScAlign> stats, bool wlas, uint seed)
    {
        var rng = new GlibcRandom(seed);
        int sp = 0;
        while (sp < stats.Count)
        {
            var las = new List<ScLas>();
            int sep = sp;
            for (; sep < stats.Count; sep++)
            {
                var e = stats[sep];
                if (stats[sp].IdA != e.IdA || stats[sp].IdB != e.IdB)
                    break;
                e.IsLas = false;
                if (e.SA < 0)
                    continue;
                if (e.FrameA < 0)
                    ScSwap(ref e.SA, ref e.EA);
                if (e.FrameB < 0)
                    ScSwap(ref e.SB, ref e.EB);
                var a = new ScLas();
                if ((e.FrameA < 0 && e.FrameB < 0) || (e.FrameA > 0 && e.FrameB > 0))
                    a.Ori = false;
                else
                {
                    a.Ori = true;
                    ScSwap(ref e.SB, ref e.EB);
                    e.SB = ScRevC(e.SB, e.SeqLenB);
                    e.EB = ScRevC(e.EB, e.SeqLenB);
                }

                long lenA = e.EA - e.SA + 1, lenB = e.EB - e.SB + 1;
                a.Score = a.WScore = lenA < lenB ? lenA : lenB;
                a.From = a.WFrom = -1;
                a.WPoint = false;
                a.Asi = e;
                las.Add(a);
            }

            LibstdcxxSort.Sort(las, (x, y) => x.Asi.SA < y.Asi.SA);
            int n = las.Count;
            if (n > 0)
            {
                for (int i = 0; i < n; i++)
                {
                    for (int j = 0; j < i; j++)
                    {
                        if (las[i].Ori != las[j].Ori)
                            continue;
                        long lenA = las[i].Asi.EA - las[i].Asi.SA + 1, lenB = las[i].Asi.EB - las[i].Asi.SB + 1;
                        long len = lenA < lenB ? lenA : lenB;
                        long olapA = las[j].Asi.EA - las[i].Asi.SA + 1;
                        long olap = olapA > 0 ? olapA : 0;
                        if (las[j].Score + len - olap > las[i].WScore)
                        {
                            las[i].WFrom = j;
                            las[i].WScore = las[j].Score + len - olap;
                            las[i].WPoint = true;
                        }

                        long olapB = las[j].Asi.EB - las[i].Asi.SB + 1;
                        olap = olapB > olap ? olapB : olap;
                        if (las[j].Score + len - olap > las[i].Score)
                        {
                            las[i].From = j;
                            las[i].Score = las[j].Score + len - olap;
                        }

                        if (las[j].WScore + len - olap > las[i].WScore)
                        {
                            las[i].WFrom = j;
                            las[i].WScore = las[j].WScore + len - olap;
                            las[i].WPoint = false;
                        }
                    }
                }

                int best = 0;
                for (int i = 0; i < n; i++)
                {
                    if (wlas
                        ? las[i].WScore > las[best].WScore || (las[i].WScore == las[best].WScore && las[i].Asi.Idy > las[best].Asi.Idy)
                        : las[i].Score > las[best].Score || (las[i].Score == las[best].Score && las[i].Asi.Idy > las[best].Asi.Idy))
                        best = i;
                }

                var ties = new List<int>();
                for (int i = 0; i < n; i++)
                {
                    var asi = las[i].Asi;
                    if (las[i].Ori)
                    {
                        ScSwap(ref asi.SB, ref asi.EB);
                        asi.SB = ScRevC(asi.SB, asi.SeqLenB);
                        asi.EB = ScRevC(asi.EB, asi.SeqLenB);
                    }

                    if (asi.FrameA < 0)
                        ScSwap(ref asi.SA, ref asi.EA);
                    if (asi.FrameB < 0)
                        ScSwap(ref asi.SB, ref asi.EB);
                    if (((wlas && las[i].WScore == las[best].WScore) || (!wlas && las[i].Score == las[best].Score))
                        && (double)asi.Idy >= (double)(las[best].Asi.Idy - ScMaxPidyDiff))
                        ties.Add(i);
                }

                if (ties.Count > 1)
                    best = ties[(int)((double)ties.Count * rng.Next() / (int.MaxValue + 1.0))];
                if (wlas)
                {
                    bool wrap = false;
                    long next;
                    for (long i = best; i >= 0; i = next)
                    {
                        las[(int)i].Asi.IsLas = true;
                        if (wrap)
                        {
                            next = las[(int)i].From;
                            las[(int)i].WPoint = false;
                        }
                        else
                            next = las[(int)i].WFrom;
                        if (las[(int)i].WPoint)
                            wrap = true;
                    }
                }
                else
                {
                    for (long i = best; i >= 0; i = las[(int)i].From)
                        las[(int)i].Asi.IsLas = true;
                }
            }

            sp = sep;
        }

        foreach (var s in stats)
            if (s.SA > 0 && !s.IsLas)
                s.SA *= -1;
    }

    /// <summary><c>annotateOverlaps</c> (-o).</summary>
    private static void ScAnnotateOverlaps(List<ScAlign> stats)
    {
        foreach (var s in stats)
        {
            s.Annot = "";
            if (s.SA < 0)
                continue;
            long loR = s.SA, hiR = s.EA, loQ = s.SB, hiQ = s.EB;
            if (s.FrameA < 0)
                ScSwap(ref loR, ref hiR);
            if (s.FrameB < 0)
                ScSwap(ref loQ, ref hiQ);
            if (!(s.FrameA < 0 && s.FrameB < 0) && !(s.FrameA > 0 && s.FrameB > 0))
            {
                ScSwap(ref loQ, ref hiQ);
                loQ = ScRevC(loQ, s.SeqLenB);
                hiQ = ScRevC(hiQ, s.SeqLenB);
            }

            long maxOhang = (long)(ScMaxOhangP * (float)(hiR - loR > hiQ - loQ ? hiR - loR + 1 : hiQ - loQ + 1));
            if ((loR <= maxOhang || loQ <= maxOhang) && (hiR + maxOhang > s.SeqLenA || hiQ + maxOhang > s.SeqLenB))
            {
                if (loR <= maxOhang && loQ <= maxOhang && hiR + maxOhang > s.SeqLenA && hiQ + maxOhang > s.SeqLenB)
                    s.Annot = "[IDENTITY]";
                else if (loR <= maxOhang && hiR + maxOhang > s.SeqLenA)
                    s.Annot = "[CONTAINED]";
                else if (loQ <= maxOhang && hiQ + maxOhang > s.SeqLenB)
                    s.Annot = "[CONTAINS]";
                else if (loQ <= maxOhang)
                    s.Annot = "[END]";
                else if (loR <= maxOhang)
                    s.Annot = "[BEGIN]";
                else
                    throw new InvalidOperationException("show-coords annotateOverlaps assertion failed.");
            }
        }
    }

    /// <summary><c>generateWarnings</c> (-w): overlap/duplicate/shadow tags against the preceding live alignment of the same pair.</summary>
    private static void ScGenerateWarnings(List<ScAlign> stats)
    {
        if (stats.Count > 0)
            stats[0].Annot = "";
        for (int i = 1; i < stats.Count; i++)
        {
            var s = stats[i];
            s.Annot = "";
            if (s.SA < 0)
                continue;
            int prev = i - 1;
            while (prev >= 0 && stats[prev].SA < 0)
                prev--;
            if (prev < 0 || s.IdA != stats[prev].IdA || s.IdB != stats[prev].IdB)
                continue;
            var pv = stats[prev];
            long ps1 = pv.SA, pe1 = pv.EA, ps2 = pv.SB, pe2 = pv.EB, s1 = s.SA, e1 = s.EA, s2 = s.SB, e2 = s.EB;
            if (pv.FrameA < 0)
                ScSwap(ref ps1, ref pe1);
            if (pv.FrameB < 0)
                ScSwap(ref ps2, ref pe2);
            if (s.FrameA < 0)
                ScSwap(ref s1, ref e1);
            if (s.FrameB < 0)
                ScSwap(ref s2, ref e2);
            if (s1 == ps1 && s2 == ps2 && e1 == pe1 && e2 == pe2)
                s.Annot = "[DUPLICATE]";
            else if (s1 < ps1 && s2 < ps2 && e1 > pe1 && e2 > pe2)
                s.Annot = "[CONTAINS]";
            else if (ps1 < s1 && ps2 < s2 && pe1 > e1 && pe2 > e2)
                s.Annot = "[SHADOWED]";
            else if ((s1 >= ps1 && s1 <= pe1) || (e1 >= ps1 && e1 <= pe1))
                s.Annot = "[OVERLAPS]";
            else if ((s2 >= ps2 && s2 <= pe2) || (e2 >= ps2 && e2 <= pe2))
                s.Annot = "[OVERLAPS]";
        }
    }

    /// <summary>C <c>printf("%.{decimals}f")</c> of the exact binary value (round half to even on the exact decimal expansion, as glibc).</summary>
    internal static string CFixed(double v, int decimals)
    {
        if (double.IsNaN(v))
            return "nan";
        if (double.IsInfinity(v))
            return v > 0 ? "inf" : "-inf";
        long bits = BitConverter.DoubleToInt64Bits(v);
        bool negative = bits < 0;
        int exp = (int)((bits >> 52) & 0x7FF);
        long frac = bits & 0xFFFFFFFFFFFFFL;
        BigInteger m = exp == 0 ? frac : frac | (1L << 52);
        int e = (exp == 0 ? 1 : exp) - 1075;
        BigInteger pow10 = BigInteger.Pow(10, decimals);
        BigInteger scaled;
        if (e >= 0)
            scaled = (m << e) * pow10;
        else
        {
            BigInteger num = m * pow10, den = BigInteger.One << -e;
            scaled = BigInteger.DivRem(num, den, out BigInteger rem);
            BigInteger twice = rem * 2;
            int cmp = twice.CompareTo(den);
            if (cmp > 0 || (cmp == 0 && !scaled.IsEven))
                scaled += 1;
        }

        string digits = scaled.ToString(CultureInfo.InvariantCulture);
        if (digits.Length <= decimals)
            digits = new string('0', decimals - digits.Length + 1) + digits;
        string s = decimals == 0 ? digits : digits[..^decimals] + "." + digits[^decimals..];
        return negative ? "-" + s : s;
    }

    #endregion

    #region show-aligns

    /// <summary><c>show-aligns</c> options (<c>getopt "hqrw:x:m:c"</c>).</summary>
    public sealed record ShowAlignsOptions
    {
        /// <summary><c>-q</c>: sort alignments by query start (<c>sQ</c> as in the delta file).</summary>
        public bool SortByQuery { get; init; }
        /// <summary><c>-r</c>: sort by reference start (<c>sR</c>); wins over <see cref="SortByQuery"/>.</summary>
        public bool SortByReference { get; init; }
        /// <summary><c>-w</c>: screen width (must exceed 12, else 60; default 60 = the value of a non-terminal stdout).</summary>
        public int? ScreenWidth { get; init; }
        /// <summary><c>-m</c>: space between position markers (default 10; 0 or less disables them).</summary>
        public int MarkerWidth { get; init; } = 10;
        /// <summary><c>-c</c>: ANSI colours for nucleotide bases.</summary>
        public bool Colorize { get; init; }
        /// <summary><c>-x</c>: 1 BLOSUM45, 2 BLOSUM62 (default), 3 BLOSUM80 (similarity marks of PROMER alignments).</summary>
        public int MatrixType { get; init; } = 2;
        /// <summary>
        /// Layout of the MUMmer 3.23 binary (a real difference to 4.0.1, proven by the apt <c>show-aligns</c>): the id column is 11 characters wide
        /// (4.0.1: 12), there are no position markers (<see cref="MarkerWidth"/> is ignored; a blank line stands in), one more blank line precedes the
        /// <c>-- END</c> line, a screen width of 11 or less is rejected, and that warning names the default width (60). Default false = 4.0.1.
        /// </summary>
        public bool Mummer323Layout { get; init; }
    }

    /// <summary>Output of <see cref="ShowAligns"/>.</summary>
    /// <param name="Text">The stdout of <c>show-aligns</c>.</param>
    /// <param name="Warnings">The stderr warnings.</param>
    public sealed record ShowAlignsResult(string Text, IReadOnlyList<string> Warnings);

    private const string AnsiReset = "\u001b[0m", AnsiBold = "\u001b[1m", AnsiUnderline = "\u001b[4m";
    private const int SaLinePrefixLen = 12, SaLinePrefixLen323 = 11;

    private sealed class SaColoredBuffer
    {
        private readonly StringBuilder _buf = new();
        private bool _bright;
        private int _color = -1;

        public int Bases { get; private set; }

        public void Clear()
        {
            _buf.Clear();
            Bases = 0;
        }

        public void Add(string s)
        {
            _buf.Append(s);
            Bases += s.Length;
        }

        public void Add(char c)
        {
            _buf.Append(c);
            Bases++;
        }

        public void Reset()
        {
            if (_bright || _color != -1)
                _buf.Append(AnsiReset);
            _bright = false;
            _color = -1;
        }

        public void Color(int c, bool b)
        {
            if (c == _color && b == _bright)
                return;
            if (_bright && !b)
                Reset();
            _buf.Append("\u001b[3").Append(c.ToString(CultureInfo.InvariantCulture)).Append(b ? ";7" : "").Append('m');
            _color = c;
            _bright = b;
        }

        public override string ToString() => _buf.ToString();
    }

    private static readonly int[] SaMatrixFlat = BuildSaMatrixFlat();

    private static int[] BuildSaMatrixFlat()
    {
        var flat = new int[4 * 676];
        for (int a = 0; a < 26; a++)
            for (int b = 0; b < 26; b++)
                flat[a * 26 + b] = a == b && (a == 0 || a == 2 || a == 6 || a == 19) ? 3 : -7;
        for (int m = 1; m <= 3; m++)
            Array.Copy(PromerMatrices[m], 0, flat, m * 676, 676);
        return flat;
    }

    /// <summary>
    /// <c>show-aligns</c>: the pairwise alignments of one (reference, query) record of a delta file as text. Sequences are lower-cased, nucmer
    /// alignments compare the (reverse-complemented) bases, promer alignments the amino acids of the frame (<see cref="PromerTranslate"/>), a similar
    /// pair gets <c>+</c> (matrix score &gt; 0).
    /// </summary>
    /// <param name="delta">Parsed delta file.</param>
    /// <param name="referenceId">Reference id (first record of the delta file with this pair).</param>
    /// <param name="queryId">Query id.</param>
    /// <param name="reference">Reference FASTA records (header, sequence): the id is the header up to the first space or tab.</param>
    /// <param name="query">Query FASTA records.</param>
    /// <param name="options">Switches.</param>
    /// <returns>Text and warnings.</returns>
    /// <exception cref="ArgumentException">No alignments for the pair or a sequence is missing.</exception>
    /// <exception cref="InvalidDataException">The delta walks outside a sequence.</exception>
    public static ShowAlignsResult ShowAligns(
        DeltaFile delta, string referenceId, string queryId,
        IEnumerable<(string Id, string Sequence)> reference, IEnumerable<(string Id, string Sequence)> query, ShowAlignsOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(delta);
        ArgumentNullException.ThrowIfNull(referenceId);
        ArgumentNullException.ThrowIfNull(queryId);
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(query);
        var o = options ?? new ShowAlignsOptions();
        // -w / the marker gap are printed as that many blanks per line
        if (o.ScreenWidth > 1 << 20 || o.MarkerWidth > 1 << 20)
            throw new ArgumentOutOfRangeException(nameof(options), "ScreenWidth and MarkerWidth must be at most 1048576.");
        var warn = new List<string>();
        bool v323 = o.Mummer323Layout;
        int pre = v323 ? SaLinePrefixLen323 : SaLinePrefixLen;
        int screen = 60, marker = v323 ? 0 : o.MarkerWidth, matrix = o.MatrixType;
        if (o.ScreenWidth is int w)
        {
            screen = w;
            if (screen <= pre)
            {
                warn.Add(v323 ? "WARNING: invalid screen width 60, using default" : $"WARNING: invalid screen width {w}, using default");
                screen = 60;
            }
        }

        if (matrix < 1 || matrix > 3)
        {
            warn.Add($"WARNING: invalid matrix type {matrix}, using default");
            matrix = 2;
        }

        if (o.SortByQuery && o.SortByReference)
            warn.Add("WARNING: both -r and -q were passed, -q ignored");
        bool promer = delta.IsPromer;
        var rec = delta.Records.FirstOrDefault(r => r.Reference == referenceId && r.Query == queryId)
            ?? throw new ArgumentException($"Could not find any alignments for {referenceId} and {queryId}.");
        string r1 = SaFind(reference, referenceId, "reference"), q1 = SaFind(query, queryId, "query");
        var aligns = rec.Alignments.ToList();
        if (o.SortByReference)
            LibstdcxxSort.Sort(aligns, (x, y) => x.ReferenceStart < y.ReferenceStart);
        else if (o.SortByQuery)
            LibstdcxxSort.Sort(aligns, (x, y) => x.QueryStart < y.QueryStart);

        long lenR = r1.Length, lenQ = q1.Length;
        var sb = new StringBuilder();
        sb.Append(delta.ReferencePath).Append(' ').Append(delta.QueryPath).Append("\n\n").Append('=', screen).Append("\n-- Alignments between ").Append(referenceId).Append(" and ").Append(queryId).Append("\n\n");
        var A = new string?[7];
        var B = new string?[7];
        if (!promer)
        {
            A[1] = r1;
            A[4] = SaReverseComplement(r1);
            B[1] = q1;
            B[4] = SaReverseComplement(q1);
        }

        var buff1 = new SaColoredBuffer();
        var buff2 = new SaColoredBuffer();
        var buff3 = new StringBuilder();
        void PrintMarkers(int maxLen)
        {
            if (marker <= 0)
            {
                sb.Append('\n');
                return;
            }

            int[] maximums = [1, 10, 100, 1000, 10000, 100000, 1000000];
            int max = maximums[Math.Min(6, marker - 1)];
            sb.Append(' ', pre);
            if (o.Colorize)
                sb.Append(AnsiUnderline);
            int i = marker;
            for (; i <= maxLen - pre; i += marker)
            {
                if (i < max)
                    sb.Append(i.ToString(CultureInfo.InvariantCulture).PadLeft(marker - 1)).Append('|');
                else
                    sb.Append(' ', marker - 1).Append('|');
            }

            if (o.Colorize)
            {
                i -= marker;
                if (i < maxLen - pre)
                    sb.Append(' ', maxLen - pre - i);
                sb.Append(AnsiReset);
            }

            sb.Append('\n');
        }

        void PrintBuffers()
        {
            PrintMarkers(buff1.Bases);
            if (o.Colorize)
            {
                buff1.Reset();
                buff2.Reset();
                buff3.Append(AnsiReset);
            }

            // MUMmer 3.23 prints the amino acid alignment of a promer delta as reference, match line, query (4.0.1 and nucmer: reference, query, match line).
            if (v323 && promer)
                sb.Append(buff1).Append('\n').Append(' ', pre).Append(buff3).Append('\n').Append(buff2).Append('\n');
            else
                sb.Append(buff1).Append('\n').Append(buff2).Append('\n').Append(' ', pre).Append(buff3).Append('\n');
            buff1.Clear();
            buff2.Clear();
            buff3.Clear();
        }

        long ToFwd(long coord, long len, int frame)
        {
            long newc = coord;
            if (promer)
                newc = newc * 3 - (3 - Math.Abs(frame));
            return frame < 0 ? len - newc + 1 : newc;
        }

        void AddPrefix(SaColoredBuffer buf, long pos, long seqLen, int frame)
        {
            buf.Clear();
            buf.Add(ToFwd(pos, seqLen, frame).ToString(CultureInfo.InvariantCulture).PadRight(pre - 1) + " ");
        }

        void Append(char c1, char c2, char c3)
        {
            if (!o.Colorize || promer)
            {
                buff1.Add(c1);
                buff2.Add(c2);
            }
            else
            {
                bool mismatch = c3 == '^';
                SaBaseColor(buff1, c1, mismatch);
                SaBaseColor(buff2, c2, mismatch);
                if (buff3.Length == 0)
                    buff3.Append(AnsiBold);
            }

            buff3.Append(c3);
        }

        foreach (var ap in aligns)
        {
            long sR = ap.ReferenceStart, eR = ap.ReferenceEnd, sQ = ap.QueryStart, eQ = ap.QueryEnd;
            int frameR = 1, frameQ = 1;
            if (sR > eR)
            {
                sR = lenR - sR + 1;
                eR = lenR - eR + 1;
                frameR += 3;
            }

            if (sQ > eQ)
            {
                sQ = lenQ - sQ + 1;
                frameQ += 3;
            }

            if (promer)
            {
                frameR += (int)((sR + 2) % 3);
                frameQ += (int)((sQ + 2) % 3);
                sR = (sR + 2) / 3;
                eR /= 3;
                sQ = (sQ + 2) / 3;
            }

            int ai = frameR, bi = frameQ;
            if (frameR > 3)
                frameR = -(frameR - 3);
            if (frameQ > 3)
                frameQ = -(frameQ - 3);
            if (ai > 6 || bi > 6 || ai < 1 || bi < 1 || (!promer && ai != 1 && ai != 4) || (!promer && bi != 1 && bi != 4))
                throw new InvalidDataException("Invalid frame of a delta alignment.");
            A[ai] ??= PromerTranslate(r1, ai);
            B[bi] ??= PromerTranslate(q1, bi);
            string sa = A[ai]!, sbq = B[bi]!;
            string head = $"-- BEGIN alignment [ {(frameR > 0 ? "+" : "-")}{Math.Abs(frameR)} {ap.ReferenceStart} - {ap.ReferenceEnd} | {(frameQ > 0 ? "+" : "-")}{Math.Abs(frameQ)} {ap.QueryStart} - {ap.QueryEnd} ]";
            sb.Append(head).Append("\n\n");
            long apos = sR, bpos = sQ, remain = eR - sR + 1;
            AddPrefix(buff1, apos, lenR, frameR);
            AddPrefix(buff2, bpos, lenQ, frameQ);
            long pos = pre;
            char At(string s, long idx)
            {
                // the sequence strings are 1-based in show-aligns (index 0 is the sentinel)
                if (idx < 1 || idx > s.Length)
                    throw new InvalidDataException("The delta alignment walks outside its sequence.");
                return s[(int)idx - 1];
            }

            char Mark(long a, long b)
            {
                char x = At(sa, a), y = At(sbq, b);
                if (!promer)
                    return x == y ? ' ' : '^';
                if (x == y)
                    return x;
                int ia = SequenceCase.ToUpperAscii(x) - 'A', ib = SequenceCase.ToUpperAscii(y) - 'A';
                long flat = (long)matrix * 676 + (long)ia * 26 + ib;
                if (flat < 0 || flat >= SaMatrixFlat.Length)
                    throw new InvalidDataException("Amino-acid symbol outside the scoring matrix.");
                return SaMatrixFlat[flat] > 0 ? '+' : ' ';
            }

            void Step()
            {
                if (pos >= screen)
                {
                    PrintBuffers();
                    AddPrefix(buff1, apos, lenR, frameR);
                    AddPrefix(buff2, bpos, lenQ, frameQ);
                    pos = pre;
                }
            }

            foreach (long d0 in ap.Delta)
            {
                int sign = d0 > 0 ? 1 : -1;
                long d = Math.Abs(d0);
                long i;
                for (i = 1; i < d; i++)
                {
                    Step();
                    char c = Mark(apos, bpos);
                    Append(At(sa, apos), At(sbq, bpos), c);
                    apos++;
                    bpos++;
                    pos++;
                }

                remain -= i - 1;
                Step();
                if (sign == 1)
                {
                    char x = At(sa, apos);
                    Append(x, '.', promer ? ' ' : '^');
                    apos++;
                    remain--;
                    pos++;
                }
                else
                {
                    char y = At(sbq, bpos);
                    Append('.', y, promer ? ' ' : '^');
                    bpos++;
                    pos++;
                }
            }

            for (long i = 0; i < remain; i++)
            {
                Step();
                char c = Mark(apos, bpos);
                Append(At(sa, apos), At(sbq, bpos), c);
                apos++;
                bpos++;
                pos++;
            }

            if (pos > pre)
            {
                PrintBuffers();
                AddPrefix(buff1, apos, lenR, frameR);
                AddPrefix(buff2, bpos, lenQ, frameQ);
            }

            sb.Append(v323 ? "\n\n--   END" : "\n--   END").Append(head["-- BEGIN".Length..]).Append('\n');
        }

        sb.Append('\n').Append('=', screen).Append('\n');
        return new ShowAlignsResult(sb.ToString(), warn);
    }

    /// <summary><c>show-aligns</c> of a delta file text.</summary>
    /// <param name="deltaText">Delta file text.</param>
    /// <param name="referenceId">Reference id.</param>
    /// <param name="queryId">Query id.</param>
    /// <param name="reference">Reference records.</param>
    /// <param name="query">Query records.</param>
    /// <param name="options">Switches.</param>
    /// <returns>Text and warnings.</returns>
    public static ShowAlignsResult ShowAligns(
        string deltaText, string referenceId, string queryId,
        IEnumerable<(string Id, string Sequence)> reference, IEnumerable<(string Id, string Sequence)> query, ShowAlignsOptions? options = null)
        => ShowAligns(ParseDeltaFile(deltaText), referenceId, queryId, reference, query, options);

    private static string SaFind(IEnumerable<(string Id, string Sequence)> records, string id, string what)
    {
        foreach (var (header, seq) in records)
        {
            int n = header.IndexOfAny([' ', '\t']);
            if (string.Equals(n < 0 ? header : header[..n], id, StringComparison.Ordinal))
            {
                var chars = seq.ToCharArray();
                for (int i = 0; i < chars.Length; i++)
                    chars[i] = SequenceCase.ToLowerAscii(chars[i]);
                return new string(chars);
            }
        }

        throw new ArgumentException($"Could not find {id} in the {what} file.");
    }

    private static string SaReverseComplement(string s)
    {
        var chars = new char[s.Length];
        for (int i = 0; i < s.Length; i++)
            chars[s.Length - 1 - i] = IupacComplementLower(s[i]);
        return new string(chars);
    }

    private static void SaBaseColor(SaColoredBuffer b, char c, bool mismatch)
    {
        switch (c)
        {
            case 'a' or 'A': b.Color(2, mismatch); break;
            case 'c' or 'C': b.Color(4, mismatch); break;
            case 'g' or 'G': b.Color(0, mismatch); break;
            case 't' or 'T': b.Color(1, mismatch); break;
            default: b.Reset(); break;
        }

        b.Add(c);
    }

    #endregion
}
