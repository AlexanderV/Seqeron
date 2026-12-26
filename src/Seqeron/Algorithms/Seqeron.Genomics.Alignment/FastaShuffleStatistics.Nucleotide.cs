using System.Globalization;

namespace Seqeron.Genomics.Alignment;

// The nucleotide search of the procedure (ssearch36 -n; B09 WP114e2, row R15-14d2). Ported from the Apache-2.0 sources of FASTA 36.3.8i: initfa.c (the DNA reset of the options, init_pam2, init_pamx, the frames), apam.c (mk_n_pam,
// initpam), comp_lib9.c (the buffer size of a DNA library), compacc2.c (one shuffle per frame), scaleswn.c (proc_hist_a for nucleotide matrices, calc_thresh with the factor 1.0), karlin.c (do_karlin_a); see THIRD-PARTY-NOTICES.md.
public static partial class FastaShuffleStatistics
{
    /// <summary>Which strands of the query are compared (<c>-3</c> forward only, <c>-i</c> reverse complement only).</summary>
    public enum NucleotideStrands
    {
        /// <summary>Both strands (the default): the forward query and its reverse complement.</summary>
        Both,

        /// <summary>The forward strand only (<c>-3</c>).</summary>
        Forward,

        /// <summary>The reverse complement only (<c>-i</c>; <c>-3 -i</c> is the same).</summary>
        Reverse,
    }

    /// <summary>The options of <c>ssearch36 -n</c> that the port covers.</summary>
    public sealed record NucleotideOptions
    {
        /// <summary><c>-f</c> as a positive number (default 12 for every nucleotide matrix, also a protein matrix read as a nucleotide matrix, as measured): a gap of k residues costs <c>GapOpen + k * GapExtend</c>.</summary>
        public int? GapOpen { get; init; }

        /// <summary><c>-g</c> as a positive number (default 4).</summary>
        public int? GapExtend { get; init; }

        /// <summary><c>-r MATCH/MISMATCH</c>: the default matrix rescaled (name <c>DNA</c>); both set or both null.</summary>
        public int? Match { get; init; }

        /// <summary><c>-r MATCH/MISMATCH</c>: the mismatch score (usually negative).</summary>
        public int? Mismatch { get; init; }

        /// <summary><c>-s FILE</c>: the text of a scoring-matrix file (residue letters line, then one row per letter).</summary>
        public string? MatrixFileText { get; init; }

        /// <summary><c>-s FILE</c>: the name the program prints for the matrix, the file path as given on the command line (default <c>matrix</c>).</summary>
        public string? MatrixFileName { get; init; }

        /// <summary><c>-s NAME</c> with a protein matrix of <see cref="FastaBuiltInMatrices.Names"/>: the program reads the first rows of the 1-D matrix as nucleotide matrix.</summary>
        public string? ProteinMatrix { get; init; }

        /// <summary>The strands compared.</summary>
        public NucleotideStrands Strands { get; init; } = NucleotideStrands.Both;

        /// <summary><c>-U</c>: RNA queries, forward strand only (with <see cref="NucleotideStrands.Reverse"/> the reverse complement only), asymmetric default matrix.</summary>
        public bool Rna { get; init; }

        /// <summary><c>-k</c>: the number of shuffles.</summary>
        public int Shuffles { get; init; } = DefaultShuffles;

        /// <summary><c>-z</c> (see <see cref="Options.ZFlag"/>).</summary>
        public int ZFlag { get; init; } = 1;

        /// <summary><c>-z A,B</c>: the second flag (see <see cref="Options.ZFlag2"/>).</summary>
        public int? ZFlag2 { get; init; }

        /// <summary><c>-v</c>: the local shuffle window (0 = whole-sequence shuffle).</summary>
        public int Window { get; init; }
    }

    /// <summary>The result of a nucleotide run.</summary>
    /// <param name="Hits">One estimate per compared strand (forward first, then the reverse complement), in the order of the program's <c>s-w opt</c> lines.</param>
    /// <param name="Parameters">The text after <c>Parameters: </c> of the program's output (<c>DNA matrix (5:-4), open/ext: -12/-4</c>).</param>
    public sealed record NucleotideEstimate(IReadOnlyList<Estimate> Hits, string Parameters);

    /// <summary>
    /// Runs the procedure for nucleotide sequences (<c>ssearch36 -T 1 -q -n [options] query library</c>): the library sequence is shuffled <c>k + 1</c> times for every compared strand, the best score over the strands of a shuffle is
    /// kept, and every strand's score gets the Z-score, bit score and E-value of the same fitted statistics.
    /// </summary>
    /// <param name="query">Query sequence text (the program's reader: letters of the nucleotide alphabet, others skipped, <c>*</c> ends the sequence).</param>
    /// <param name="library">Library sequence text, the sequence that is shuffled.</param>
    /// <param name="options">Scoring, gaps, strands, <c>-k</c>, <c>-z</c>, <c>-v</c>.</param>
    /// <param name="workerSeed">Seed of the worker generator (<see cref="SeedFromMicroseconds"/>).</param>
    /// <param name="mainSeed">Seed of the main generator.</param>
    /// <exception cref="NotSupportedException">The program takes a path that is not ported, crashes, never ends or runs into undefined behaviour (refused, never approximated).</exception>
    public static NucleotideEstimate RunNucleotide(string query, string library, NucleotideOptions options, int workerSeed = 1, int mainSeed = 1)
    {
        ArgumentNullException.ThrowIfNull(library);
        var (setup, parameters) = PrepareNucleotide(query, options, workerSeed, mainSeed);
        int[] lib = FastaNucleotideScoring.Encode(library);
        var hits = Execute(setup, lib, options.Shuffles, options.ZFlag, options.ZFlag2, options.Window, workerSeed, mainSeed);
        return new NucleotideEstimate(hits, parameters);
    }

    internal static (Setup Setup, string Parameters) PrepareNucleotide(string query, NucleotideOptions options, int workerSeed, int mainSeed, bool extended = false, int[]? queryCodes = null)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(options);
        ValidateCommon(options.Shuffles, options.Window, workerSeed, mainSeed);
        int[] q = queryCodes ?? (extended ? Ssearch36Extended.EncodeNucleotideQuery(query) : FastaNucleotideScoring.Encode(query));
        if (q.Length == 0)
            throw new ArgumentException("The query must hold at least one residue.");

        var scoring = BuildScoring(options, out int gapOpen, out int gapExtend);
        if (gapOpen < 0 || gapExtend < 0)
            throw new ArgumentOutOfRangeException(nameof(options), "Gap costs are positive numbers (-f 12 -g 4 is gapOpen 12, gapExtend 4).");
        // the byte kernel of the program stops with a fatal error when the scores of the matrix span more than 255
        int min = int.MaxValue, max = int.MinValue;
        for (int i = 1; i < FastaNucleotideScoring.XCode; i++)
        {
            for (int j = 1; j < FastaNucleotideScoring.XCode; j++)
            {
                min = Math.Min(min, scoring.Table[i, j]);
                max = Math.Max(max, scoring.Table[i, j]);
            }
        }

        if (max - min > 255)
            throw new NotSupportedException($"The scores of the matrix span {max - min} (more than 255): the program stops with 'Fatal error. Score out of range for 8-bit SSE2 datatype' (refused).");

        int[] reverse = extended ? FastaNucleotideScoring.ReverseComplementExtended(q) : FastaNucleotideScoring.ReverseComplement(q);
        bool reverseOnly = options.Strands == NucleotideStrands.Reverse;
        bool forwardOnly = options.Strands == NucleotideStrands.Forward || (options.Rna && !reverseOnly);
        int[][] queries = [q, reverse];
        bool[] isReverse = [false, true];
        if (reverseOnly)
        {
            queries = [reverse];
            isReverse = [true];
        }
        else if (forwardOnly)
        {
            queries = [q];
            isReverse = [false];
        }

        FastaUngappedKarlin.CheckNucleotideRange(scoring.Table, scoring.Low, scoring.High);
        var scanTable = (int[,])scoring.Table.Clone();
        int[,]? alignTable = null;
        if (extended)
        {
            // -S: the scan table is pam2[1]; the program's byte profile takes its bias from the extended table (the codes 1 .. 33)
            (alignTable, scanTable) = Ssearch36Extended.BuildNucleotideTables(scoring.Table);
            min = int.MaxValue;
            for (int i = 1; i < 2 * FastaNucleotideScoring.XCode; i++)
            {
                for (int j = 1; j < 2 * FastaNucleotideScoring.XCode; j++)
                    min = Math.Min(min, scanTable[i, j]);
            }
        }

        int[,]? wordTable = null;
        if (queries.Any(x => Array.IndexOf(x, 0) >= 0))
        {
            wordTable = (int[,])scanTable.Clone();
            int width = scanTable.GetLength(1);
            for (int j = 0; j < width; j++)
                wordTable[0, j] = WordProfileOfCodeZero;
            // the byte profile of code 0: the low byte of -BIGNUM - bias, applied with the bias added back
            int byteEffective = (((-BigNumber - min) % 256) + 256) % 256 + min;
            for (int j = 0; j < width; j++)
                scanTable[0, j] = byteEffective;

            // the alignment and the display use pam2[0], where the code 0 (the complement of X, a base that is no base) scores -BIGNUM against everything
            if (alignTable is null)
            {
                alignTable = (int[,])scoring.Table.Clone();
                for (int j = 0; j < width; j++)
                    alignTable[0, j] = alignTable[j, 0] = -BigNumber;
            }
        }

        var setup = new Setup
        {
            WordTable = wordTable,
            ByteLimit = 255 - (byte)(-min),
            Queries = queries,
            ReverseFrames = isReverse,
            Table = scanTable,
            AlignTable = alignTable,
            GapOpen = gapOpen,
            GapExtend = gapExtend,
            BufferCapacity = 625,
            LFact = 1.0,
            AltschulGish = n0 => NucleotideAltschulGish(scoring, gapOpen, gapExtend, n0),
            UngappedKarlin = () => FastaUngappedKarlin.TryComputeNucleotide(scoring.Table, scoring.Low, scoring.High, out var kar)
                ? kar
                : throw new UndefinedBehaviourException("The ungapped Karlin-Altschul parameters of the matrix are undefined (non-negative expected score under equal base frequencies): the statistics that need them read uninitialised memory in the program (valgrind: use of uninitialised values; refused)."),
            Composition = (frame, lib2, n) => NucleotideComposition(queries[frame], lib2, scoring, n),
            Nucleotide = true,
        };
        string parameters = scoring.Name + " matrix (" + scoring.High.ToString(CultureInfo.InvariantCulture) + ":" + scoring.Low.ToString(CultureInfo.InvariantCulture) + "), open/ext: "
            + (-gapOpen).ToString(CultureInfo.InvariantCulture) + "/" + (-gapExtend).ToString(CultureInfo.InvariantCulture);
        return (setup, parameters);
    }

    private const int BigNumber = 500000000;   // defs.h BIGNUM: pam2[0][i][j] of the program
    private const int WordProfileOfCodeZero = -25856;   // (short)(unsigned short)(-BIGNUM), the word of the 16-bit profile

    private static FastaNucleotideScoring.Scoring BuildScoring(NucleotideOptions o, out int gapOpen, out int gapExtend)
    {
        if ((o.Match is null) != (o.Mismatch is null))
            throw new ArgumentException("Match and Mismatch (-r MATCH/MISMATCH) are given together.");
        int modes = (o.Match is not null ? 1 : 0) + (o.MatrixFileText is not null ? 1 : 0) + (o.ProteinMatrix is not null ? 1 : 0);
        if (modes > 1)
            throw new ArgumentException("Only one of -r, a matrix file and a protein matrix name.");
        gapOpen = o.GapOpen ?? 12;
        gapExtend = o.GapExtend ?? 4;
        if (o.Match is { } match)
            return FastaNucleotideScoring.FromMatchMismatch(match, o.Mismatch!.Value, o.Rna);
        if (o.MatrixFileText is { } text)
            return FastaNucleotideScoring.FromFile(text, o.MatrixFileName ?? "matrix", gapOpen, gapExtend);
        if (o.ProteinMatrix is { } name)
        {
            if (!FastaBuiltInMatrices.Names.Contains(name, StringComparer.OrdinalIgnoreCase))
                throw new NotSupportedException($"'{name}' is not a FASTA built-in matrix.");
            return FastaNucleotideScoring.FromProteinMatrix(name, ProgramMatrixName(name), gapOpen, gapExtend);
        }

        return FastaNucleotideScoring.Default(o.Rna);
    }

    // the name that the program prints for a standard matrix (std_pams[].name)
    // (measured: the Parameters line of the program for every built-in matrix; four names differ from the abbreviation)
    internal static string ProgramMatrixName(string abbreviation) => abbreviation.ToUpperInvariant() switch
    {
        "P250" => "PAM250",
        "OPT5" => "OPTIMA5",
        "VT200" => "VTM200",
        "P120" => "PAM120",
        var other => other,
    };

    // proc_hist_a for nucleotide matrices: the table of the matrix class (name and extreme scores), the measured response of the program
    private static Stat NucleotideAltschulGish(FastaNucleotideScoring.Scoring scoring, int gapOpen, int gapExtend, int n0)
    {
        string cls;
        if (scoring.Name == "DNA" || (scoring.High == 5 && scoring.Low == -4))
            cls = "NT54";
        else if (scoring.Name == "+3/-2" || (scoring.High == 3 && scoring.Low == -2))
            cls = "NT32";
        else if (scoring.Name == "+1/-3" || (scoring.High == 1 && scoring.Low == -3))
            cls = "NT13";
        else
            cls = "NTX";
        if (!FastaAltschulGishTable.TryGet(cls, gapOpen, gapExtend, out var p))
            throw new UndefinedBehaviourException($"No Altschul/Gish parameters for the nucleotide matrix class with gap costs -f {gapOpen} -g {gapExtend}: the program prints 0.000 / 0.000 / 0.000 and scores with uninitialised memory (undefined behaviour, refused).");
        return AltschulGishStat(p.Lambda, p.K, p.H, n0);
    }
}
