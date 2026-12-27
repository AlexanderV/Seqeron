#pragma warning disable S127, S3358, S1066, S3776, S107, S1854, IDE0059, S2325, S138, S1541
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAligner
{
    #region MAFFT 7.505: the pairwise aligners of the X-INS-i strategies (the external programs of pairlocalalign -s / -G / -B / -T / -H)

    /// <summary>
    /// The pairwise aligner of an X-INS-i strategy: the letter of <c>pairlocalalign</c> (<c>s</c> MXSCARNA, <c>G</c> DAFS, <c>B</c> / <c>T</c> LaRA, <c>H</c> FOLDALIGN) and the external program.
    /// </summary>
    /// <param name="Algorithm">The letter of the algorithm.</param>
    /// <param name="Program">The program: (the second input, the input of sequences) to the text of its output file (null: it wrote none). The second input is the file <c>_bpp</c> (<c>s</c>, <c>G</c>), the parameter file of LaRA (<c>B</c>, <c>T</c>) or the options of FOLDALIGN (<c>H</c>).</param>
    /// <param name="ParameterWord">The word that follows <c>-p</c> (<c>$laraparams</c>).</param>
    /// <param name="Parameters">The text of the parameter file of LaRA as the script copies it.</param>
    /// <param name="LibraryDirectory">The directory of the programs (<c>-d $prefix</c>).</param>
    /// <param name="GlobalFoldalign"><c>--foldalignglobalpair</c>: <c>-o -global</c> and the gap penalties of the global alignment.</param>
    internal sealed record MafftExternalPairs(char Algorithm, Func<string, string, string?> Program, string LibraryDirectory, string ParameterWord = "", string Parameters = "", bool GlobalFoldalign = false);

    internal sealed partial class MafftRun
    {
        /// <summary>The external pairwise aligner of the run (<see cref="MafftExternalPairs"/>).</summary>
        internal MafftExternalPairs? PairProgram { get; init; }

        private CStream? _pairOutput;
        private string[] _bpp = Array.Empty<string>();

        private static bool IsProgramAlgorithm(char alg) => alg is 's' or 'G' or 'B' or 'T' or 'H';

        /// <summary>
        /// The refusal for the heap overflow of <c>pairlocalalign -H</c> (FOLDALIGN) with three or more sequences: <c>putlocalhom_ext( ..., localhomtable[i]+j, ... )</c> indexes the row i of the table with the column j, but the row has only <c>njob - i</c>
        /// entries (the same defect as with <c>-R</c>).
        /// </summary>
        private static NotSupportedException FoldalignHeapOverflow(int i, int j, int njob) => UndefinedBehaviour(
            $"pairlocalalign -H writes the alignment of the pair ({i}, {j}) of {njob} sequences behind the row {i} of its table of local homologies (the row holds {njob - i} entries; putlocalhom_ext indexes it with j, not j - i); "
            + "the installed program stops with a segmentation fault for three or more sequences");

        /// <summary><c>t2u</c> of <c>pairlocalalign.c</c>: A, G, C in lower case, T and U to u, every other character to n.</summary>
        private static string T2u(string s)
        {
            var c = new char[s.Length];
            for (int i = 0; i < s.Length; i++)
                c[i] = s[i] switch { 'A' or 'a' => 'a', 'T' or 't' or 'U' or 'u' => 'u', 'G' or 'g' => 'g', 'C' or 'c' => 'c', _ => 'n' };
            return new string(c);
        }

        private static void Fgets(CStream file, ref string buffer, int size) => buffer = file.Fgets(size) ?? buffer;

        private static int Peek(CStream file)
        {
            int c = file.Fgetc();
            if (c >= 0)
                file.Ungetc(c);
            return c;
        }

        /// <summary><c>myfgets</c> (<c>io.c</c>): a line without its end, cut at <paramref name="limit"/> characters. It never returns when the file ends inside a line.</summary>
        private static void Myfgets(CStream file, ref string buffer, int limit)
        {
            if (file.Eof)
                return;
            var sb = new StringBuilder();
            int c = 0;
            for (int i = 0; i < limit && (c = file.Fgetc()) != '\n'; i++)
                sb.Append((char)Checked(c));
            while (c != '\n')
                c = Checked(file.Fgetc());
            buffer = sb.ToString();

            static int Checked(int c) =>
                c >= 0 ? c : throw new ArgumentException("The output of the pairwise aligner ends inside the lines that pairlocalalign reads: myfgets of the program waits for a line end for ever.");
        }

        /// <summary><c>load1SeqWithoutName_new</c> without its filter: everything up to a '&gt;' at the start of a line.</summary>
        private static string LoadBlock(CStream file)
        {
            var sb = new StringBuilder();
            int before = '\n';
            while (true)
            {
                int c = file.Fgetc();
                if (c < 0)
                    break;
                if (c == '>' && before == '\n')
                {
                    file.Ungetc(c);
                    break;
                }
                sb.Append((char)c);
                before = c;
            }
            return sb.ToString();
        }

        private static string Write1Seq(string s)
        {
            var sb = new StringBuilder();
            for (int j = 0; j < s.Length; j += 60)
                sb.Append(s.AsSpan(j, Math.Min(60, s.Length - j))).Append('\n');
            return sb.ToString();
        }

        private static string NumberedFasta(string[] sequences)
        {
            var sb = new StringBuilder();
            for (int i = 0; i < sequences.Length; i++)
                sb.Append('>').Append((i + 1).ToString(CultureInfo.InvariantCulture)).Append('\n').Append(sequences[i]).Append('\n');
            return sb.ToString();
        }

        private string? CallPairProgram(string second, string input, string program)
        {
            try
            {
                return PairProgram!.Program(second, input);
            }
            catch (ArgumentException)
            {
                throw new MafftProgramFailureException("Error in " + program + "\n");
            }
        }

        /// <summary>
        /// The part of <c>pairalign</c> in front of the pairs: <c>foldalign210</c> and <c>mafft_lara</c> align the whole set at once (FOLDALIGN gets the sequences after <c>t2u</c>, and they stay so), MXSCARNA and DAFS need the base-pairing probabilities of the file
        /// <c>hat4</c> (<c>preparebpp</c>).
        /// </summary>
        private void PreparePairProgram(string[] bseq)
        {
            if (PairProgram == null)
                throw new NotSupportedException("The pair library of this alignment method needs an external aligner.");
            switch (G.Alg)
            {
                case 'H':
                    Report("Calling FOLDALIGN with option '" + G.FoldalignOptions + "'\n");
                    for (int i = 0; i < bseq.Length; i++)
                        bseq[i] = T2u(bseq[i]);
                    _pairOutput = CallPairProgram(G.FoldalignOptions, NumberedFasta(bseq), "foldalign") is { } foldalign ? new CStream(foldalign) : null;
                    Report("done.\n");
                    break;
                case 'B' or 'T':
                    Report("Running " + (G.Alg == 'T' ? "SLARA" : "LARA") + " (Bauer et al. http://www.planet-lisa.net/)\n");
                    _pairOutput = CallPairProgram(PairProgram.Parameters, NumberedFasta(bseq), "lara") is { } lara ? new CStream(lara) : null;
                    Report("done.\n");
                    break;
                default:
                    Report("Preparing bpp\n");
                    _bpp = ReadBpp(bseq.Length);
                    Report("done.\n");
                    Report(G.Alg == 's' ? "Running MXSCARNA (Tabei et al. http://www.ncrna.org/software/mxscarna)\n" : "Running DAFS (Sato et al. http://www.ncrna.org/)\n");
                    break;
            }
        }

        /// <summary><c>preparebpp</c> / <c>readhat4</c>: the lines of every entry of <c>hat4</c>.</summary>
        private string[] ReadBpp(int njob)
        {
            if (string.IsNullOrEmpty(Hat4Text)) // no wrapper has written the file (--rnaalifold alone)
                throw new MafftProgramFailureException("Cannot open hat4\n");
            var file = new CStream(Hat4Text);
            var bpp = new string[njob];
            string line = "";
            for (int i = 0; i < njob; i++)
            {
                if (Peek(file) != '>')
                    throw new MafftProgramFailureException("Format error\n");
                Fgets(file, ref line, 999);
                var sb = new StringBuilder();
                while (Peek(file) is not ('>' or -1))
                {
                    Fgets(file, ref line, 999);
                    if (line.Length > 99)
                        throw UndefinedBehaviour("a line of hat4 of more than 99 characters is copied into 100 bytes (readhat4)");
                    sb.Append(line);
                }
                bpp[i] = sb.ToString();
            }
            return bpp;
        }

        /// <summary>
        /// One pair of the external aligners (<c>callmxscarna_giving_bpp</c>, <c>calldafs_giving_bpp</c>, <c>recalllara</c>, <c>recallpairfoldalign</c>): the aligned rows replace <paramref name="a"/> and <paramref name="b"/>; the result is the score of the pair.
        /// </summary>
        private double AlignByProgram(int i, int j, ref string a, ref string b, out int off1, out int off2)
        {
            off1 = 0;
            off2 = 0;
            if (G.Alg == 'H')
                return RecallFoldalign(i, j, ref a, ref b, out off1, out off2);
            string line = "";
            if (G.Alg is 'B' or 'T')
            {
                if (_pairOutput == null)
                    throw new MafftProgramFailureException("Cannot open _laraout\n");
                string original1 = T2u(a), original2 = T2u(b);
                Fgets(_pairOutput, ref line, 999);
                Myfgets(_pairOutput, ref line, 9999);
                a = line;
                Myfgets(_pairOutput, ref line, 9999);
                b = line;
                string ungapped1 = T2u(GapPick0(a)), ungapped2 = T2u(GapPick0(b));
                if (ungapped1 != original1 || ungapped2 != original2)
                    throw new MafftProgramFailureException("SEQUENCE CHANGED!!\n*mseq1  = " + a + "\nungap1  = " + ungapped1 + "\nori1    = " + original1 + "\n*mseq2  = " + b + "\nungap2  = " + ungapped2 + "\nori2    = " + original2 + "\n");
                return ScoreAlignedByProgram(a, b);
            }
            bool mxscarna = G.Alg == 's';
            string input = ">1\n" + Write1Seq(T2u(a)) + ">2\n" + Write1Seq(T2u(b));
            string name = mxscarna ? "mxscarna" : "dafs";
            string output = CallPairProgram(">a\n" + _bpp[i] + ">b\n" + _bpp[j], input, name)
                ?? throw new MafftProgramFailureException("Cannot open _" + i.ToString(CultureInfo.InvariantCulture) + "-" + j.ToString(CultureInfo.InvariantCulture) + "/_" + name + "out\n");
            var file = new CStream(output);
            if (!mxscarna)
            {
                Myfgets(file, ref line, 999);
                Fgets(file, ref line, 999);
                Myfgets(file, ref line, 999);
            }
            Fgets(file, ref line, 999);
            a = OnlyAlpha(LoadBlock(file), G.Dorp == 'd');
            Fgets(file, ref line, 999);
            b = OnlyAlpha(LoadBlock(file), G.Dorp == 'd');
            return ScoreAlignedByProgram(a, b);
        }

        /// <summary><c>naivepairscore11( *mseq1, *mseq2, penalty )</c> of the rows that an external aligner returned.</summary>
        private double ScoreAlignedByProgram(string a, string b)
        {
            if (b.Length < a.Length)
                throw UndefinedBehaviour("the pairwise aligner returned rows of different lengths: naivepairscore11 reads past the end of the second one");
            foreach (char c in a.Concat(b))
                if (c != '-' && (c >= 0x80 || G.AminoN[c] < 0))
                    throw UndefinedBehaviour("the pairwise aligner returned a character outside the alphabet: the score table is read outside its bounds");
            return NaivePairScore11(a, b[..a.Length], G.Penalty);
        }

        /// <summary>
        /// <c>recallpairfoldalign</c> and <c>readpairfoldalign</c>: the alignment of FOLDALIGN of the pair; where it has none, the global (<c>-global</c>) or local alignment of MAFFT is used, whose score is the score of the pair in both cases.
        /// </summary>
        private double RecallFoldalign(int i, int j, ref string a, ref string b, out int off1, out int off2)
        {
            if (_pairOutput == null)
                throw new MafftProgramFailureException("Cannot open _foldalignout\n");
            var (aln1, aln2, of1, of2) = ReadPairFoldalign(_pairOutput, a, b, i, j);
            var m1 = new[] { a };
            var m2 = new[] { b };
            double value;
            if (G.FoldalignOptions.Contains("-global", StringComparison.Ordinal))
            {
                Report("Calling G__align11\n");
                value = G__align11(G.NDisConsweightMulti, m1, m2, _nlenmax * 2, G.Outgap, G.Outgap);
                off1 = 0;
                off2 = 0;
            }
            else
            {
                Report("Calling L__align11\n");
                value = L__align11(G.NDisConsweightMulti, 0.0, m1, m2, _nlenmax * 2, true, out off1, out off2);
            }
            if (aln1.Length == 0)
            {
                Report("FOLDALIGN returned no alignment between " + (i + 1).ToString(CultureInfo.InvariantCulture) + " and " + (j + 1).ToString(CultureInfo.InvariantCulture) + ".  Sequence alignment is used instead.\n");
                a = m1[0];
                b = m2[0];
            }
            else
            {
                a = aln1;
                b = aln2;
                off1 = of1;
                off2 = of2;
            }
            return value;
        }

        private (string Aln1, string Aln2, int Of1, int Of2) ReadPairFoldalign(CStream file, string s1, string s2, int q1, int q2)
        {
            string line = "";
            void SkipTo(string prefix)
            {
                while (!file.Eof)
                {
                    Fgets(file, ref line, 999);
                    if (line.StartsWith(prefix, StringComparison.Ordinal))
                        break;
                }
            }
            SkipTo("; ALIGNING");
            string expected = "; ALIGNING            " + (q1 + 1).ToString(CultureInfo.InvariantCulture) + " against " + (q2 + 1).ToString(CultureInfo.InvariantCulture) + "\n";
            if (line != expected)
                throw new MafftProgramFailureException("Error in FOLDALIGN\nqstr = " + expected + ", but gett = " + line + "\n");
            int size = _nlenmax * 2 + 1;
            var map1 = new int[size];
            var map2 = new int[size];
            string residue = "", column = "";
            int alnlen = 0;
            void ReadBlock(int[] map)
            {
                SkipTo("; --------");
                while (!file.Eof)
                {
                    Fgets(file, ref line, 999);
                    if (line.StartsWith("; ********", StringComparison.Ordinal))
                        break;
                    // sscanf( "%c %c %s %s %d %d" ): the third and fourth fields are read; a line with fewer keeps the fields of the line before
                    int p = 0;
                    void Blank()
                    {
                        while (p < line.Length && line[p] is ' ' or '\t' or '\n' or '\r' or '\v' or '\f')
                            p++;
                    }
                    string? Word()
                    {
                        Blank();
                        int from = p;
                        while (p < line.Length && line[p] is not (' ' or '\t' or '\n' or '\r' or '\v' or '\f'))
                            p++;
                        return p > from ? line[from..p] : null;
                    }
                    if (p < line.Length)
                    {
                        p++;
                        Blank();
                        if (p < line.Length)
                        {
                            p++;
                            if (Word() is { } third)
                            {
                                residue = third;
                                if (Word() is { } fourth)
                                    column = fourth;
                            }
                        }
                    }
                    alnlen = MafftGlobals.CAtoi(column);
                    int position = MafftGlobals.CAtoi(residue);
                    if (alnlen < 1 || alnlen > size)
                        throw UndefinedBehaviour("readpairfoldalign writes outside its tables: a column of the output of FOLDALIGN is not in 1.." + size.ToString(CultureInfo.InvariantCulture));
                    map[alnlen - 1] = position - 1;
                }
            }
            ReadBlock(map1);
            int first = alnlen;
            ReadBlock(map2);
            if (first != alnlen)
                throw new MafftProgramFailureException("Error in foldalign?\n");
            var row1 = new StringBuilder();
            var row2 = new StringBuilder();
            int of1 = 0, of2 = 0;
            char Residue(string s, int position)
            {
                if (position < 0)
                    return '-';
                return position < s.Length ? s[position] : throw UndefinedBehaviour("readpairfoldalign reads past the end of a sequence: the output of FOLDALIGN names a residue that does not exist");
            }
            for (int k = 0; k < alnlen; k++)
            {
                row1.Append(Residue(s1, map1[k]));
                row2.Append(Residue(s2, map2[k]));
            }
            for (int k = 0; k < alnlen; k++)
            {
                of1 = map1[k];
                if (of1 > -1)
                    break;
            }
            for (int k = 0; k < alnlen; k++)
            {
                of2 = map2[k];
                if (of2 > -1)
                    break;
            }
            return (row1.ToString(), row2.ToString(), of1, of2);
        }

        /// <summary>
        /// The program <c>pairlocalalign</c> with an external aligner (<c>-G</c>, <c>-B</c>, <c>-T</c>, <c>-H</c>): the alignments of every pair, the distances to the file <c>hat2</c> and the blocks to the file <c>hat3</c>.
        /// </summary>
        internal PairlocalalignResult PairlocalalignExternal(IReadOnlyList<string> seq0, IReadOnlyList<string> names)
        {
            int njob = seq0.Count;
            if (njob < 2)
                throw new MafftProgramFailureException("At least 2 sequences should be input!\nOnly " + njob.ToString(CultureInfo.InvariantCulture) + " sequence found.\n");
            var seq = seq0.ToArray();
            _njob = njob;
            _nlenmax = seq.Max(x => x.Length);
            var (iscore, localhom) = PairLocalAlign(seq, standalone: true);
            return new PairlocalalignResult(WriteHat2(iscore, names), G.StoreLocalhom != 0 ? WriteHat3Half(localhom, njob) : "");
        }

        /// <summary>The file <c>hat3</c> of the pairs (i &lt; j) of <c>pairlocalalign</c>.</summary>
        private static string WriteHat3Half(MafftLocalHom[][] localhom, int njob)
        {
            var hat3 = new StringBuilder();
            for (int i = 0; i < njob - 1; i++)
            {
                for (int j = i + 1; j < njob; j++)
                {
                    for (var t = localhom[i][j - i]; t != null; t = t.Next)
                    {
                        if (t.Opt == -1.0)
                            continue;
                        hat3.Append(i).Append(' ').Append(j).Append(' ').Append(t.Overlapaa).Append(' ').Append(MafftGlobals.F(t.Opt, 7, 5)).Append(' ')
                            .Append(t.Start1).Append(' ').Append(t.End1).Append(' ').Append(t.Start2).Append(' ').Append(t.End2).Append(" h\n");
                    }
                }
            }
            return hat3.ToString();
        }
    }

    #endregion
}
