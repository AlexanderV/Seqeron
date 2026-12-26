// SPDX-License-Identifier: GPL-2.0-or-later
// Derived from T-Coffee 13.41 (https://github.com/cbcrg/tcoffee), Copyright (C) Centre National de la Recherche Scientifique (CNRS), Cedric Notredame; GPL-2.0-or-later. ProbCons 1.12 (public domain) is hosted here too.
// Part of Seqeron.Genomics.TCoffee, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;

using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.TCoffee;

/// <summary>
/// The result of <see cref="TCoffeeAligner.TCoffeeAlnCompare"/>: exit status, standard output, standard error and the files the run wrote (name to text), as <c>t_coffee -other_pg aln_compare</c> produces them;
/// <see cref="Scores"/> holds the numbers of an alignment comparison (null for the <c>-pep</c> / <c>-count</c> / <c>-lib</c> modes and after a failure).
/// </summary>
public sealed record TCoffeeAlnCompareResult(int ExitCode, string Stdout, string Stderr, IReadOnlyDictionary<string, string> Files, TCoffeeAlnCompareScores? Scores = null);

/// <summary>
/// One line of an <c>aln_compare</c> table: for every category the percentage of the reference pairs of the category that the second alignment reproduces (<see cref="Percent"/>), the share of all pairs of the line that
/// fall into the category (<see cref="CategoryShare"/>, the number in brackets), the number of pairs of the line (<see cref="Pairs"/>) and the similarity of the aligned residues (<see cref="Similarity"/>).
/// </summary>
public sealed record TCoffeeAlnCompareLine(double Similarity, IReadOnlyList<double> Percent, IReadOnlyList<double> CategoryShare, int Pairs);

/// <summary>The numbers of one alignment comparison: the total line (<c>t</c>), one line per sequence (<c>s</c>) and one per sequence pair (<c>p</c>, in the order (0,1), (0,2), ..., (1,2), ...).</summary>
public sealed record TCoffeeAlnCompareScores(IReadOnlyList<string> Sequences, IReadOnlyList<string> Categories, TCoffeeAlnCompareLine Total,
    IReadOnlyList<TCoffeeAlnCompareLine> PerSequence, IReadOnlyList<TCoffeeAlnCompareLine> PerPair);

public static partial class TCoffeeAligner
{
    private const string TcCmpProgram = "T-COFFEE";
    private const string TcCmpVersion = "Version_13.41.0.28bdc39";
    private const char TcCmpUndefinedResidue = '>';

    private sealed class TcCmpOptions
    {
        public string Mode = "sp";
        public string Al1 = string.Empty, Al1Original = string.Empty, Al2 = string.Empty, Al2Original = string.Empty;
        public string Lib = string.Empty, Pep1 = string.Empty, Pep2 = string.Empty;
        public bool PepCompare, Count, PrintPair, OutputAln;
        public int Threshold = 100;
        public string OutputAlnFile = "stdout", OutputAlnFormat = "clustalw", OutputAlnModif = "lower";
        public string IoFile = "stdout", IoFormat = "ht";
        public char SepLeft = '[', SepRight = ']';
        public string CategoryList = "[*][*]=[ALL]", SimCategoryList = "[*][*]=[ALL]", SimAln = "al1", SimMatrix = string.Empty;
        public List<(string File, string Format, List<string> Symbols)> Structures = new();
    }

    private sealed class TcCmpRun
    {
        public required IReadOnlyDictionary<string, string> Inputs { get; init; }
        public StringBuilder Stdout { get; } = new();
        public StringBuilder Stderr { get; } = new();
        public Dictionary<string, string> Outputs { get; } = new(StringComparer.Ordinal);

        public bool Exists(string file) => file.Length > 0 && Inputs.ContainsKey(file);

        public void Write(string file, string text, bool append = false)
        {
            switch (file)
            {
                case "stdout": Stdout.Append(text); break;
                case "stderr": Stderr.Append(text); break;
                case "/dev/null": break;
                default: Outputs[file] = append && Outputs.TryGetValue(file, out var old) ? old + text : text; break;
            }
        }

        // the text of an input, or of a temporary file the program would have written
        public string Read(string file) => Inputs[file];
    }

    /// <summary>
    /// <c>t_coffee -other_pg aln_compare</c> of T-Coffee 13.41 on text files: the comparison of a test alignment (<c>-al2</c>) with a reference (<c>-al1</c>) by residue pairs (<c>-compare_mode sp</c>, the default),
    /// by columns (<c>column</c>) or by whole columns (<c>tc</c>), per category of residue pairs given by structure strings (<c>-st</c>, <c>-io_cat</c>), with the similarity of the aligned residues, the
    /// reference re-printed with the reproduced pairs in upper case (<c>-output_aln</c>), the comparison with a T-Coffee library (<c>-lib</c>) and the comparison of the sequences only (<c>-pep</c>, <c>-count</c>).
    /// Every name in <paramref name="arguments"/> refers to <paramref name="files"/>; files the program writes (<c>-f</c>, <c>-output_aln_file</c>) come back in <see cref="TCoffeeAlnCompareResult.Files"/>.
    /// </summary>
    /// <remarks>
    /// Where the program stops with a crash (unreadable alignment, alignments without a common sequence, a structure string longer than the alignment, the option <c>-pep1</c> with any file, a sequence comparison without
    /// <c>-al1</c>, ...) the result has exit status 1 and a message on standard error; so does a second or later <c>-st</c> that does not give a character to every residue, where the program reads uninitialized memory.
    /// Of the formats of <c>-output_aln_format</c> the alignment formats (the two Clustal headers, FASTA, MSF, PIR, PHYLIP and their aliases) are written. Differences from the program: it names its temporary files in the messages of the <c>-pep</c> / <c>-count</c> / <c>-lib</c> modes and in
    /// the warnings about differing sequences (here the names given are printed); the CPU time in the header of <c>-output_aln_format aln</c> is 0.00.
    /// </remarks>
    /// <param name="arguments">The command line without <c>t_coffee -other_pg aln_compare</c>.</param>
    /// <param name="files">Input files: name to text.</param>
    /// <param name="cancellationToken">Cancellation.</param>
    /// <exception cref="ArgumentNullException">A null argument, element or file text.</exception>
    public static TCoffeeAlnCompareResult TCoffeeAlnCompare(IReadOnlyList<string> arguments, IReadOnlyDictionary<string, string>? files = null, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(arguments);
        SequenceAligner.RequireProgramCall(arguments, files);
        using var cancelScope = AlignmentCancellation.Enter(cancellationToken);
        var run = new TcCmpRun { Inputs = files ?? new Dictionary<string, string>() };
        if (arguments.Count == 0 || arguments[0] is "h" or "-h" or "help" or "-help" or "-man" or "?")
        {
            run.Stderr.Append(TcCmpHelp);
            return new TCoffeeAlnCompareResult(0, string.Empty, run.Stderr.ToString(), run.Outputs);
        }

        int exit = 0;
        TCoffeeAlnCompareScores? scores = null;
        try
        {
            scores = TcCmpMain(TcCmpParse(arguments.Where(a => a.Length > 0).ToList(), run), run);
        }
        catch (TCoffeeProgramStopException e)
        {
            run.Stderr.Append('\n').Append(e.Message).Append('\n');
            exit = 1;
        }

        return new TCoffeeAlnCompareResult(exit, run.Stdout.ToString(), run.Stderr.ToString(), run.Outputs, scores);
    }

    private const string TcCmpHelp =
        "\nPROGRAM: " + TcCmpProgram + " (" + TcCmpVersion + ")\n******INPUT***************************\n-al1 al1_file\n-al2 al2_file\n-compare_mode [sp] or column or tc\n-pep (compare only the sequences\n-count\n" +
        "-pep1 pep1_file\n-pep1 pep2_file\n-st  str_file st_format conversion\n   **st_format:  aln, pep\n   **conversion: 3d_ali,  conv abcZ #X\nNOTE: Several structures in a row are possible\n\n" +
        "****DISTANCE MEASURE*****************\n-sim_cat category_format  or category_name\n       **category_format: [*][*]=[tot]\n       **category_name  : 3d_ali (<=>[h][h]+[e][e]=[Struc]\n" +
        "-sim_matrix matrix_name\n          **matrix_name: idmat,pam250mt..\n-sim_aln al1 or al2\n\n****COMPARISON***********************\n-io_cat category_format or category_name\n" +
        "      **category_format: [*][*]=[tot]\n      **category_name  : 3d_ali(<=>[h][h]+[e][e]=[Struc];[*][*]=[Tot]\n\nNOTE: if two structures:\n[he.123][#]=[he123VShe123];[beh.*][he.2345]=[other]\n\n" +
        "****OUTPUT****************************\n-f stdout\n   stderr\n   file_name\n-io_format hts\n           H ->large Header\n           h ->small Header\n           t ->global (average)results\n" +
        "           s ->average results for each sequence\n           p ->results for each pair of sequences\n-print_pair           Print structures of pair residues and correctness by ref\n" +
        "-output_aln           Outputs al1 with conserved bits in Upper\n-output_aln_threshold [100]\n-output_aln_file      [stdout]\n-output_aln_format    [clustalw]\n-output_aln_motif     [lower]\n";

    private static bool TcCmpIsNumber(string s) =>
        double.TryParse(s, NumberStyles.AllowLeadingSign | NumberStyles.AllowDecimalPoint | NumberStyles.AllowExponent, CultureInfo.InvariantCulture, out _);

    private static int TcCmpAtoi(string s)
    {
        int i = 0;
        while (i < s.Length && TcCmpIsCSpace(s[i])) i++;
        bool negative = false;
        if (i < s.Length && s[i] is '+' or '-') negative = s[i++] == '-';
        long v = 0;
        while (i < s.Length && char.IsAsciiDigit(s[i]) && v < int.MaxValue) v = (v * 10) + (s[i++] - '0');
        return (int)Math.Clamp(negative ? -v : v, int.MinValue, int.MaxValue);
    }

    private static List<string> TcCmpSymbols(string name) => name switch
    {
        "3d_ali" => new() { "gih", "eb", "x", "#l" },
        "all" => Enumerable.Range(0, 26).SelectMany(a => new[] { new string((char)('a' + a), 2), new string((char)('A' + a), 2) }).Append("--").ToList(),
        "set1" => new() { "ilvmfywhktcagH", "reqdnsP", "--", "#l" },
        "set2" => new() { "gsacT", "ndtvpS", "ilkreqL", "--", "#l" },
        "any" => new() { "*x" },
        _ => new(),
    };

    private static TcCmpOptions TcCmpParse(List<string> argv, TcCmpRun run)
    {
        var o = new TcCmpOptions();
        int a = 0;
        bool NextIsFlag() => argv.Count <= a + 1 || (argv[a + 1].StartsWith('-') && !TcCmpIsNumber(argv[a + 1]));
        string Value()
        {
            if (a + 1 >= argv.Count) throw new TCoffeeProgramStopException("ERROR: option " + argv[a] + " needs a value");
            return argv[++a];
        }

        while (a < argv.Count)
        {
            string arg = argv[a];
            switch (arg)
            {
                case "-f": o.IoFile = Value(); break;
                case "-sim_aln": o.SimAln = Value(); break;
                case "-sim_matrix": o.SimMatrix = Value(); break;
                case "-compare_mode": o.Mode = Value(); break;
                case "-sim_cat":
                    {
                        string v = Value();
                        if (v.StartsWith('[')) o.SimCategoryList = v;
                        else if (v == "3d_ali") o.SimCategoryList = "[b][b]+[h][h]=[struc]";
                        else run.Stderr.Append('\n').Append(v).Append(": Unknown category for distance measure");
                        break;
                    }

                case "-grep_value": Value(); Value(); break;
                case "-lib": o.Lib = Value(); break;
                case "-al": o.Al2 = Value(); break;
                case "-al1": o.Al1 = o.Al1Original = Value(); break;
                case "-al2": o.Al2 = o.Al2Original = Value(); break;
                case "-pep1": o.PepCompare = true; o.Pep1 = Value(); break;
                case "-pep2": o.PepCompare = true; o.Pep2 = Value(); break;
                case "-pep": o.PepCompare = true; break;
                case "-count": o.Count = true; break;
                case "-print_pair": o.PrintPair = true; break;
                case "-output_aln": o.OutputAln = true; break;
                case "-output_aln_threshold": o.Threshold = TcCmpAtoi(Value()); break;
                case "-output_aln_file": o.OutputAlnFile = Value(); break;
                case "-output_aln_format": o.OutputAlnFormat = Value(); break;
                case "-output_aln_modif": o.OutputAlnModif = Value(); break;
                case "-st":
                    {
                        string file = Value(), format = "pep";
                        if (!NextIsFlag() && argv[a + 1] is "pep" or "aln") format = argv[++a];
                        var symbols = new List<string>();
                        if (!NextIsFlag() && argv[a + 1] == "conv")
                        {
                            a++;
                            while (!NextIsFlag()) symbols.Add(argv[++a]);
                        }
                        else
                        {
                            symbols = TcCmpSymbols(!NextIsFlag() ? argv[++a] : "any");
                        }

                        o.Structures.Add((file, format, symbols));
                        break;
                    }

                case "-sep":
                    if (!NextIsFlag())
                    {
                        char s = argv[++a][0];
                        (o.SepLeft, o.SepRight) = s switch
                        {
                            '{' or '}' => ('{', '}'),
                            '[' or ']' => ('[', ']'),
                            '(' or ')' => ('(', ')'),
                            _ => (s, s),
                        };
                    }
                    else
                    {
                        o.SepLeft = o.SepRight = ' ';
                    }

                    break;
                case "-io_cat":
                    {
                        string v = Value();
                        if (v.StartsWith('[')) o.CategoryList = v;
                        else if (v == "3d_ali") o.CategoryList = "[b][b]+[h][h]=[struc];[*][*]=[tot]";
                        break;
                    }

                default:
                    if (arg.StartsWith("-io_f", StringComparison.Ordinal))
                    {
                        o.IoFormat = Value();
                        break;
                    }

                    run.Stdout.Append("\nOPTION ").Append(arg).Append(" UNKNOWN[FATAL]\n");
                    throw new TCoffeeProgramStopException("ERROR: OPTION " + arg + " UNKNOWN");
            }

            a++;
        }

        return o;
    }

    // ---------- sequences and their reconciliation ----------

    // The program scores a pair of residues as M[r1 - 'A'][r2 - 'A']: a character below 'A' (a digit, punctuation) or above 127 reads outside the matrix, and every such alignment ends in a crash or in
    // "IMPOSSIBLE TO RECONCILIATE". Two sequences of which one is empty are not scored.
    private static void TcCmpCheckScorable(string seq1, string seq2)
    {
        string a = TcCmpUngap(seq1), b = TcCmpUngap(seq2);
        if (a.Length == 0 || b.Length == 0) return;
        foreach (char c in a.Concat(b))
            if (c is < 'A' or > '\u007f')
                throw new TCoffeeProgramStopException("ERROR: two different forms of one sequence have to be aligned and they hold the character '" + c + "'; the program reads outside its scoring matrix there");
    }

    // `align_two_sequences` for two ungapped sequences (lower-cased), letters outside the matrix range score as the absent letter j
    private static string TcCmpForDp(string s)
    {
        var chars = TcCmpUngap(s).ToLowerInvariant().ToCharArray();
        for (int i = 0; i < chars.Length; i++)
            if (chars[i] is < 'A' or > 'z')
                chars[i] = 'j';
        return new string(chars);
    }

    // `build_consensus (seq1, seq2, mode)`: the alignment with gop = gep = 0 (cfasta first, then Myers-Miller) merged column by column; null when both alignments pair two different letters
    private static string? TcCmpConsensus(string seq1, string seq2)
    {
        TcCmpCheckScorable(seq1, seq2);
        string a = TcCmpForDp(seq1), b = TcCmpForDp(seq2);
        if (a.Length == 0 || b.Length == 0) return a.Length == 0 ? b : a;
        var matrix = TcMatrix.IdMat;
        int l1 = a.Length, l2 = b.Length;
        Func<int, int, int> cost = (i, j) => matrix.Score(a[i], b[j]) * TcScoreK;
        var diagonals = TcDiagonalsByKtup(a, b, 3, cost);
        int step = Math.Max((int)Math.Log(Math.Max(Math.Min(l1, l2), 1)), 20);
        int maxChosen = l1 + l2 - 1;
        int chosen = Math.Min(20 + step, maxChosen);
        var result = TcMakeFastaGotoh(l1, l2, TcExtractNDiagonals(l1, l2, diagonals, chosen, 0), cost, 0, 0, 2);
        int score = result.Score, newScore = 0;
        while (newScore != score && chosen < maxChosen)
        {
            AlignmentCancellation.ThrowIfRequested();
            score = newScore;
            chosen = Math.Min(chosen + step, maxChosen);
            result = TcMakeFastaGotoh(l1, l2, TcExtractNDiagonals(l1, l2, diagonals, chosen, 0), cost, 0, 0, 2);
            newScore = result.Score;
        }

        var (ra, rb) = TcMasksToRows(a, b, result.Present1, result.Present2);
        string? consensus = Merge(ra, rb);
        if (consensus != null) return consensus;
        (ra, rb) = TcMyersMiller(a, b, matrix, 0, 0);
        return Merge(ra, rb);

        static string? Merge(string x, string y)
        {
            var sb = new StringBuilder(x.Length);
            for (int c = 0; c < x.Length; c++)
            {
                if (x[c] == '-') sb.Append(y[c]);
                else if (y[c] == '-' || x[c] == y[c]) sb.Append(x[c]);
                else return null;
            }

            return sb.ToString();
        }
    }

    // `merge_seq (IN, OUT)`: the sequences of IN are added to OUT; a sequence present in both with different letters is reconciled
    private static void TcCmpMerge(List<(string Name, string Seq)> input, string inputFile, List<(string Name, string Seq)> output, string outputFile, TcCmpRun run)
    {
        foreach (var (name, seq) in input)
        {
            int s = output.FindIndex(r => r.Name == name);
            if (s < 0)
            {
                output.Add((name, seq));
                continue;
            }

            // case_insensitive_strcmp stops at the end of the added sequence: a prefix of the stored one counts as equal
            if (output[s].Seq.StartsWith(seq, StringComparison.OrdinalIgnoreCase)) continue;
            run.Stderr.Append("[DEBUG_RECONCILIATION:add_sequence]\n").Append(seq).Append('\n').Append(output[s].Seq).Append('\n');
            run.Stderr.Append("\nDISCREPANCY:").Append(name).Append(" in [").Append(inputFile).Append("] and  [").Append(outputFile).Append("]\n\n");
            string consensus = TcCmpConsensus(seq, output[s].Seq)
                ?? throw new TCoffeeProgramStopException("IMPOSSIBLE TO RECONCILIATE SOME SEQUENCES[FATAL:" + TcCmpProgram + "]");
            output[s] = (name, consensus);
        }
    }

    private static List<(string Name, string Seq)> TcCmpToSequences(TcCmpAln aln) =>
        aln.Names.Select((n, i) => (n, TcCmpUngap(aln.Rows[i]))).ToList();

    // ---------- the program ----------

    private static TCoffeeAlnCompareScores? TcCmpMain(TcCmpOptions o, TcCmpRun run)
    {
        // the texts the program reads: the two alignments are first reduced to their common sequences
        string al1Text = run.Exists(o.Al1) ? run.Read(o.Al1) : string.Empty;
        string al2Text = run.Exists(o.Al2) ? run.Read(o.Al2) : string.Empty;
        if (run.Exists(o.Al1) && run.Exists(o.Al2))
            (al1Text, al2Text) = TcCmpTrimFiles(al1Text, o.Al1, al2Text, o.Al2);

        bool alnCompare = !(o.PepCompare || o.Count);

        foreach (var file in new[] { o.Al1, o.Al2, o.Pep1, o.Pep2 })
            if (file.Length > 0 && !run.Exists(file))
                throw new TCoffeeProgramStopException("ERROR: " + file + " DOES NOT EXIST[FATAL:" + TcCmpProgram + "]");

        if (o.Lib.Length > 0)
        {
            TcCmpLibrary(o, al2Text, run);
            return null;
        }

        // read_seq_in_n_list: every input is read once and the sequences are merged (differences are reported here already)
        var total = new List<(string Name, string Seq)>();
        string totalFile = string.Empty;
        void Add(List<(string Name, string Seq)> sequences, string file)
        {
            if (total.Count == 0)
            {
                total.AddRange(sequences);
                totalFile = file;
            }
            else
            {
                TcCmpMerge(sequences, file, total, totalFile, run);
            }
        }

        if (o.Al1.Length > 0) Add(TcCmpToSequences(TcCmpReadAlignment(al1Text, o.Al1)), o.Al1);
        if (o.Al2.Length > 0) Add(TcCmpToSequences(TcCmpReadAlignment(al2Text, o.Al2)), o.Al2);
        var pep2 = o.Pep2.Length > 0 ? TcCmpQuickRead(run.Read(o.Pep2), o.Pep2) : null;
        if (pep2 != null) Add(pep2.Select(r => (r.Name, TcCmpUngap(r.Seq))).ToList(), o.Pep2);

        if (!alnCompare)
        {
            TcCmpSequenceComparison(o, al1Text, al2Text, pep2, run);
            return null;
        }

        return TcCmpAlignments(o, al1Text, al2Text, run);
    }

    // `trim_aln_file` (second alignment in FASTA) or seq2name_seq.pl + seq2intersection.pl
    private static (string, string) TcCmpTrimFiles(string al1, string name1, string al2, string name2)
    {
        if (al2.Length == 0 || al2[0] != '>')
        {
            string n1 = TcCmpSeq2NameSeq(al1, name1), n2 = TcCmpSeq2NameSeq(al2, name2);
            var (common1, common2) = (TcCmpIntersection(n1, n2), TcCmpIntersection(n2, n1));
            if (common1.Length == 0 || common2.Length == 0) throw TcCmpNothingInCommon(name1, name2);
            return (common1, common2);
        }

        var a = TcCmpReadAlignment(al1, name1);
        var index = new Dictionary<string, int>(StringComparer.Ordinal);
        for (int i = 0; i < a.Names.Count; i++) index[a.Names[i]] = i;
        var out1 = new StringBuilder();
        var out2 = new StringBuilder();
        foreach (var (name, seq) in TcCmpNextFastaRecords(al2))
        {
            if (!index.TryGetValue(name, out int i)) continue;
            // the entry without a name (see TcCmpFastaRecords) has an empty row, not one of gaps
            out1.Append('>').Append(name).Append('\n').Append(name.Length == 0 ? Array.Empty<char>() : a.Rows[i]).Append('\n');
            out2.Append('>').Append(name).Append('\n').Append(seq).Append('\n');
        }

        if (out1.Length == 0) throw TcCmpNothingInCommon(name1, name2);
        return (out1.ToString(), out2.ToString());
    }

    // `get_next_fasta_sequence` of the program's quick trim: a record starts with '>'; its name is the first word of that line, its sequence the lines up to the next line that starts with '>'. The program then
    // returns to the end of the last sequence line it read; after a record without any line that is the position behind its '>', so the reading stops there (the following records are lost).
    private static IEnumerable<(string Name, string Seq)> TcCmpNextFastaRecords(string text)
    {
        int pos = 0;
        while (pos < text.Length && text[pos] == '>')
        {
            int back = ++pos; // the position the program remembers: just behind the '>'
            int next = LineEnd(pos);
            string header = text[pos..next];
            int word = 0;
            string name = TcCmpScanToken(header, ref word);
            var seq = new StringBuilder();
            bool atHeader = false;
            pos = next;
            while (pos < text.Length && !atHeader)
            {
                next = LineEnd(pos);
                atHeader = text[pos] == '>';
                if (!atHeader)
                {
                    seq.Append(text, pos, next - pos);
                    back = next;
                    pos = next;
                }
            }

            if (atHeader) pos = back;
            yield return (name, seq.ToString());
        }

        int LineEnd(int from)
        {
            int end = text.IndexOf('\n', from);
            return end < 0 ? text.Length : end + 1;
        }
    }

    private static TCoffeeProgramStopException TcCmpNothingInCommon(string name1, string name2) =>
        new("ERROR: " + name1 + " and " + name2 + " have no sequence name in common (when the second file starts with '>' it is read as FASTA)");

    // ---------- -pep / -count ----------

    private static void TcCmpSequenceComparison(TcCmpOptions o, string al1Text, string al2Text, List<(string Name, string Seq)>? pep2, TcCmpRun run)
    {
        if (o.Pep1.Length > 0) throw new TCoffeeProgramStopException("ERROR: -pep1: the program stops here with a segmentation fault, whatever the file");
        if (o.Al1.Length == 0) throw new TCoffeeProgramStopException("ERROR: no first alignment (-al1): the program stops with a segmentation fault");
        var sa = TcCmpToSequences(TcCmpReadAlignment(al1Text, o.Al1));
        // the second set: -pep2, else -al2, else the first one again
        var sb = sa;
        string buf1 = o.Al1, buf2 = o.Al1;
        if (pep2 != null)
        {
            (sb, buf2) = (pep2, o.Pep2);
        }
        else if (o.Al2.Length > 0)
        {
            (sb, buf2) = (TcCmpToSequences(TcCmpReadAlignment(al2Text, o.Al2)), o.Al2);
        }
        var text = new StringBuilder();
        if (o.Count)
        {
            text.Append("Number of seq: ").Append(sa.Count).Append(' ').Append(sa.Count).Append('\n');
            foreach (var (name, seq) in sa)
                text.Append(name.PadRight(15)).Append(' ').Append(seq.Length).Append(' ').Append(seq.Length).Append('\n');
        }

        bool different = false;
        if (sa.Count != sb.Count)
        {
            text.Append("DIFFERENCE TYPE 1: Different number of sequences ").Append(sa.Count.ToString(CultureInfo.InvariantCulture).PadLeft(3))
                .Append('/').Append(sb.Count.ToString(CultureInfo.InvariantCulture).PadLeft(3));
            different = true;
        }

        if (sb.Count < sa.Count) throw new TCoffeeProgramStopException("ERROR: the second set has fewer sequences than the first (the program stops here with a segmentation fault)");
        static string Norm(string s) => TcCmpUngap(s.ToLowerInvariant());
        for (int a = 0; a < sa.Count; a++)
            if (Norm(sa[a].Seq) != Norm(sb[a].Seq))
            {
                text.Append("DIFFERENCE TYPE 2: ").Append(sa[a].Name).Append(" is different in the 2 files\n");
                different = true;
            }

        for (int a = 0; a < sa.Count; a++)
        {
            int la = Norm(sa[a].Seq).Length, lb = Norm(sb[a].Seq).Length;
            if (la != lb)
            {
                text.Append("DIFFERENCE TYPE 3: ").Append(sa[a].Name).Append(" has != length in the 2 files (").Append(la).Append('-').Append(lb).Append(")\n");
                different = true;
            }
        }

        if (different)
            text.Append("\nDIFFERENCES found between:\n\t").Append(buf1).Append("\n\t").Append(buf2).Append("\n**********\n\n");
        run.Write(o.IoFile, text.ToString());
    }

    // ---------- -lib ----------

    private static void TcCmpLibrary(TcCmpOptions o, string al2Text, TcCmpRun run)
    {
        if (!run.Exists(o.Lib)) throw new TCoffeeProgramStopException("ERROR: " + o.Lib + " DOES NOT EXIST[FATAL:" + TcCmpProgram + "]");
        var (names, lengths, entries) = TcCmpReadLibrary(run.Read(o.Lib), o.Lib);
        run.Stdout.Append(o.Lib).Append("  ").Append(o.Al2).Append('\n');
        if (o.Al2.Length == 0) throw new TCoffeeProgramStopException("ERROR: no alignment to compare with the library (-al or -al2)");
        var b = TcCmpReadAlignment(al2Text, o.Al2);
        int n = b.Names.Count;
        if (n > names.Count) throw new TCoffeeProgramStopException("ERROR: the alignment has more sequences than the library (the program reads past its arrays)");
        var rows = new char[n][];
        for (int j = 0; j < n; j++)
        {
            int i = b.Names.IndexOf(names[j]);
            if (i < 0) throw new TCoffeeProgramStopException("ERROR: library sequence " + names[j] + " is not in the alignment (the program reads an unset row)");
            rows[j] = b.Rows[i];
        }

        var pairs = new HashSet<(int S1, int R1, int S2, int R2)>();
        for (int x = 0; x < n - 1; x++)
            for (int y = x + 1; y < n; y++)
            {
                AlignmentCancellation.ThrowIfRequested();
                int rx = 0, ry = 0;
                for (int c = 0; c < b.Length; c++)
                {
                    bool gx = TcCmpIsGap(rows[x][c]), gy = TcCmpIsGap(rows[y][c]);
                    if (!gx) rx++;
                    if (!gy) ry++;
                    if (gx || gy) continue;
                    pairs.Add((x, rx, y, ry));
                    pairs.Add((y, ry, x, rx));
                }
            }

        long totalWeight = 0, alignedWeight = 0;
        var first = new Dictionary<(int, int, int), (int R2, int W)>();
        foreach (var (key, w) in entries)
        {
            totalWeight += w;
            var k = (key.S1, key.R1, key.S2);
            if (!first.TryGetValue(k, out var f) || key.R2 < f.R2) first[k] = (key.R2, w);
        }

        foreach (var p in pairs)
        {
            // the program looks every aligned residue up in the library's table of the sequence, which ends at its length there
            if (p.R1 > lengths[p.S1])
                throw new TCoffeeProgramStopException("ERROR: " + o.Al2 + " holds more residues of " + names[p.S1] + " than the library; the program reads outside its tables there");
            if (entries.ContainsKey(p))
                alignedWeight += first[(p.S1, p.R1, p.S2)].W;
        }

        int total = unchecked((int)totalWeight), aligned = unchecked((int)alignedWeight);
        double ratio = (double)aligned / total;
        run.Stdout.Append("SCORE:  ").Append(aligned).Append("   ").Append(total).Append("    ")
            .Append(double.IsNaN(ratio) ? "-nan" : CFormat.Fixed(ratio, 3)).Append('\n');
    }

    private static void TcCmpSkipSpace(string text, ref int pos)
    {
        while (pos < text.Length && TcCmpIsCSpace(text[pos])) pos++;
    }

    private static void TcCmpSkipCommentLines(string text, ref int pos)
    {
        while (pos < text.Length && text[pos] == '!')
        {
            int end = text.IndexOf('\n', pos);
            pos = end < 0 ? text.Length : end + 1;
        }
    }

    // fscanf "%d": white space, an optional sign, digits; null when no digit follows
    private static int? TcCmpScanInt(string text, ref int pos)
    {
        TcCmpSkipSpace(text, ref pos);
        int i = pos, sign = 1;
        if (i < text.Length && text[i] is '+' or '-') sign = text[i++] == '-' ? -1 : 1;
        if (i >= text.Length || !char.IsAsciiDigit(text[i])) return null;
        long value = 0;
        while (i < text.Length && char.IsAsciiDigit(text[i])) value = Math.Min(value * 10 + (text[i++] - '0'), int.MaxValue);
        pos = i;
        return (int)value * sign;
    }

    // `read_constraint_list_file` of a TC_LIB_FORMAT_01 library: the entries in both directions, an entry named twice keeps the larger weight
    private static (List<string> Names, List<int> Lengths, Dictionary<(int S1, int R1, int S2, int R2), int> Entries) TcCmpReadLibrary(string text, string fileName)
    {
        if (!text.Contains("TC_LIB_FORMAT_01", StringComparison.Ordinal) && !text.Contains("T-COFFEE_LIB_FORMAT_01", StringComparison.Ordinal) &&
            !text.Contains("SEQ_1_TO_N", StringComparison.Ordinal))
            throw new TCoffeeProgramStopException("ERROR: " + fileName + " is not a TC_LIB_FORMAT_01 library");
        // the sequence list is read with fscanf ("%d", then "%s %d %s" per sequence): fields are separated by any white space; lines beginning with '!' between them are comments
        int pos = 0;
        TcCmpSkipCommentLines(text, ref pos);
        int nseq = TcCmpScanInt(text, ref pos) ?? 0;
        var names = new List<string>();
        var lengths = new List<int>();
        for (int i = 0; i < nseq; i++)
        {
            TcCmpSkipSpace(text, ref pos);
            TcCmpSkipCommentLines(text, ref pos);
            string name = TcCmpScanToken(text, ref pos);
            int? length = TcCmpScanInt(text, ref pos);
            string seq = TcCmpScanToken(text, ref pos);
            if (name.Length == 0 || length == null || seq.Length == 0) throw new TCoffeeProgramStopException("ERROR: " + fileName + ": the sequence list is truncated");
            if (names.Contains(name)) throw new TCoffeeProgramStopException("ERROR: " + fileName + ": sequence " + name + " is listed twice");
            names.Add(name);
            lengths.Add(seq.Length);

            // the comment lines right behind an entry may carry its genomic position; aln_compare ends in a segmentation fault on such a library
            TcCmpSkipSpace(text, ref pos);
            while (pos < text.Length && text[pos] == '!')
            {
                int end = text.IndexOf('\n', pos);
                end = end < 0 ? text.Length : end + 1;
                var words = text[(pos + 1)..end].Split(' ', StringSplitOptions.RemoveEmptyEntries);
                if (words.Length > 0 && words[0] is "SG" or "SD" or "ST" or "EN" or "SL")
                    throw new TCoffeeProgramStopException("ERROR: " + fileName + ": a genomic annotation line (!" + words[0] + "); the program stops with a segmentation fault");
                pos = end;
            }
        }

        // the entries: the whole file again, from the first line that begins with '#'
        var entries = new Dictionary<(int, int, int, int), int>();
        bool start = false;
        int s1 = -1, s2 = -1, number = 0;
        foreach (var buf in TcCmpPerlLines(text))
        {
            number++;
            if (buf.StartsWith('!') || (!buf.StartsWith('#') && !start)) continue;
            TCoffeeProgramStopException Error() => new("Parsing Error [L:" + number.ToString(CultureInfo.InvariantCulture) + " F:" + fileName + " S:" + buf.TrimEnd() + "]");
            if (buf.StartsWith('#'))
            {
                start = true;
                int at = 1;
                int? first = TcCmpScanInt(buf, ref at), second = first == null ? null : TcCmpScanInt(buf, ref at);
                if (first == null || second == null) throw Error();
                (s1, s2) = (first.Value - 1, second.Value - 1);
                if (s1 < 0 || s2 < 0 || s1 >= nseq || s2 >= nseq) throw Error();
                continue;
            }

            // "r1 r2 weight ..." or, for a block, "+BLOCK+ length r1 r2 weight ..."
            int read = 0, position = 0, count = 1;
            bool block = buf.StartsWith('+');
            if (block)
            {
                if (TcCmpScanToken(buf, ref position).Length > 0) read++;
                int? size = TcCmpScanInt(buf, ref position);
                if (size != null) (count, read) = (size.Value, read + 1);
            }

            var field = new int[3];
            for (int i = 0; i < 3; i++)
            {
                int? value = TcCmpScanInt(buf, ref position);
                if (value == null) break;
                (field[i], read) = (value.Value, read + 1);
            }

            int r1 = field[0], r2 = field[1], w = field[2];
            if (count < 0) throw Error();
            for (int i = 0; i < count; i++, r1++, r2++)
            {
                AlignmentCancellation.ThrowIfRequested();
                if (r1 > lengths[s1] || r2 > lengths[s2] || read < 3) throw Error();
                if (r1 < 0 || r2 < 0) throw new TCoffeeProgramStopException("ERROR: " + fileName + ": a negative residue number; the program reads outside its arrays there");
                // the program looks residue r up in an array whose element 0 holds the number of the sequence: residue 0 stands for that number
                int a = r1 == 0 ? s1 : r1, b = r2 == 0 ? s2 : r2;
                if (a <= 0 || b <= 0 || w <= 0) continue;
                Put((s1, a, s2, b), w);
                Put((s2, b, s1, a), w);
            }
        }

        return (names, lengths, entries);

        void Put((int, int, int, int) key, int w) => entries[key] = entries.TryGetValue(key, out int old) ? Math.Max(old, w) : w;
    }
}
