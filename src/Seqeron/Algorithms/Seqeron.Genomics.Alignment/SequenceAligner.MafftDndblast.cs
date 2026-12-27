#pragma warning disable S3776, S107, S1541, S138, S1854, S1121, S127, S3358, S1066, S5443
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAligner
{
    #region MAFFT 7.505: dndblast (--blastpair): blastall for every sequence (the pair library), fasta34 for the distances

    internal sealed partial class MafftRun
    {
        /// <summary>A character buffer of the C program: what <c>fgets</c> and <c>strcpy</c> write stays behind the terminating NUL until something else is written over it.</summary>
        private sealed class CBuffer
        {
            private char[] _c;

            internal CBuffer(int size) => _c = new char[size];

            internal int Capacity => _c.Length;

            /// <summary>Something has been written into the buffer (a static buffer of the program that nothing has written holds zeros).</summary>
            internal bool Written { get; private set; }

            /// <summary>The character at <paramref name="i"/> (a byte behind the buffer reads 0).</summary>
            internal char this[int i] => i < _c.Length ? _c[i] : '\0';

            /// <summary><c>strcpy</c> / <c>fgets</c>: the text and the NUL at the start of the buffer.</summary>
            internal void Write(string s)
            {
                Written = true;
                if (s.Length + 1 > _c.Length)
                    Array.Resize(ref _c, Math.Max(s.Length + 1, _c.Length * 2));
                s.CopyTo(0, _c, 0, s.Length);
                _c[s.Length] = '\0';
            }

            /// <summary><c>fgets( buffer, size, fp )</c>: false (and the buffer stays) when nothing could be read.</summary>
            internal bool Gets(CStream stream, int size)
            {
                if (stream.Fgets(size) is not { } line)
                    return false;
                Write(line);
                return true;
            }

            /// <summary><c>!strncmp( prefix, buffer, strlen( prefix ) )</c>.</summary>
            internal bool Starts(string prefix) => prefix.Length <= _c.Length && _c.AsSpan(0, prefix.Length).SequenceEqual(prefix);

            /// <summary>The C string that starts at <paramref name="offset"/>.</summary>
            internal string At(int offset)
            {
                if (offset >= _c.Length)
                    return "";
                int end = Array.IndexOf(_c, '\0', offset);
                return new string(_c, offset, (end < 0 ? _c.Length : end) - offset);
            }

            /// <summary><c>pt = buffer; while( *++pt != '&lt;' ); *pt = 0;</c></summary>
            internal void CutAtNextTag()
            {
                int p = _c.Length > 1 ? Array.IndexOf(_c, '<', 1) : -1;
                if (p < 0)
                    throw UndefinedBehaviour("a line of the XML of blastall has no '<' behind its sequence: dndblast scans behind its buffer");
                _c[p] = '\0';
            }
        }

        /// <summary><c>ReadBlastm7</c> (<c>io.c</c>) with its buffers: <c>al</c>, <c>qal</c>, <c>tal</c> and the numbers of the hits are static (they keep what the call before wrote).</summary>
        private sealed class BlastM7Reader
        {
            private readonly CBuffer _b = new(256), _al = new(1024), _qal = new(1024), _tal = new(1024);
            private readonly Dictionary<int, int> _junban = new();

            /// <summary>The synthetic value of the <c>%p</c> of a block that <c>calloc</c> returned (the address in the program changes from run to run).</summary>
            internal long Address = 0x55555bf90000;

            private int Junban(int count) => _junban.TryGetValue(count, out int j) ? j : 0;

            private void SkipTo(CStream s, string prefix)
            {
                while (_b.Gets(s, 255))
                {
                    if (_b.Starts(prefix))
                        break;
                }
            }

            private void SequenceTo(CStream s, string prefix, CBuffer target)
            {
                // fgets( al, N-100, fp ) reads the whole line
                while (_al.Gets(s, int.MaxValue))
                {
                    if (_al.Starts(prefix))
                        break;
                }

                // the first query has no hit: "al" has never been read into, the copy is empty and the search for the tag runs through the zeros of the static storage to its end
                if (!_al.Written)
                    throw new MafftCrashException("dndblast");
                target.Write(_al.At(24));
                target.CutAtNextTag();
            }

            internal int Read(MafftGlobals g, string xml, double[] dis, MafftLocalHom[] localhomlist, StringBuilder err)
            {
                var s = new CStream(xml);
                int count = 0, nlocalhom = 0;
                double sumscore = 0.0;
                while (!s.Eof)
                {
                    AlignmentCancellation.ThrowIfRequested();
                    while (_b.Gets(s, 255))
                    {
                        if (_b.Starts("          <Hit_def>") || _b.Starts("              <Hsp_num>"))
                            break;
                    }

                    if (_b.Starts("          <Hit_def>"))
                    {
                        _junban[count] = MafftGlobals.CAtoi(_b.At(31));
                        nlocalhom = 0;
                    }

                    SkipTo(s, "              <Hsp_score>");
                    double score = MafftGlobals.CAtof(_b.At(25));
                    sumscore += score;
                    SkipTo(s, "              <Hsp_query-from>");
                    int qstart = MafftGlobals.CAtoi(_b.At(30)) - 1;
                    SkipTo(s, "              <Hsp_query-to>");
                    SkipTo(s, "              <Hsp_hit-from>");
                    int tstart = MafftGlobals.CAtoi(_b.At(28)) - 1;
                    SkipTo(s, "              <Hsp_hit-to>");
                    SkipTo(s, "              <Hsp_align-len>");
                    SequenceTo(s, "              <Hsp_qseq>", _qal);
                    SequenceTo(s, "              <Hsp_hseq>", _tal);

                    int hit = Junban(count);
                    if (hit < 0 || hit >= localhomlist.Length)
                        throw UndefinedBehaviour("a hit of blastall names a sequence that is not in the database: dndblast writes behind its tables");
                    nlocalhom += AddBlocks(g, localhomlist[hit], qstart, tstart, nlocalhom, err);

                    SkipTo(s, "            </Hsp>");
                    _b.Gets(s, 255);
                    if (_b.Starts("          </Hit_hsps>"))
                    {
                        dis[hit] = sumscore;
                        count++;
                        sumscore = 0.0;
                        _b.Gets(s, 255);
                        _b.Gets(s, 255);
                        if (_b.Starts("      </Iteration_hits>"))
                            break;
                    }
                }

                return count;
            }

            private MafftLocalHom NewBlock(MafftLocalHom after) =>
                after.Next = new MafftLocalHom { Start1 = 0, End1 = 0, Start2 = 0, End2 = 0, Opt = 0.0, Overlapaa = 0, Importance = 0.0, Korh = '\0' };

            /// <summary>
            /// <c>addlocalhom_r</c> (<c>io.c</c>): the ungapped runs of one HSP (and one more block at its end) behind the <paramref name="skip"/> blocks the HSPs of the hit before it have left; with its debugging lines, which the program
            /// writes to standard error.
            /// </summary>
            private int AddBlocks(MafftGlobals g, MafftLocalHom head, int off1, int off2, int skip, StringBuilder err)
            {
                err.Append("pt1 = \n").Append(_qal.At(0)).Append("\n, pt2 = \n").Append(_tal.At(0)).Append('\n');
                var first = head;
                if (skip != 0)
                {
                    while (--skip > 0)
                        first = first.Next ?? throw UndefinedBehaviour("the blocks of a hit of blastall are not in the list of its pair: dndblast follows a null pointer");
                    first = NewBlock(first);
                    err.Append("tmppt = (nil), localhompt = 0x").Append(Address.ToString("x", CultureInfo.InvariantCulture)).Append('\n');
                    Address += 0x50;
                }

                var tmppt = first;
                int pos1 = off1, pos2 = off2, start1 = 0, start2 = 0, st = 0, blocks = 0, sumoverlap = 0;
                double score = 0.0, sumscore = 0.0;

                void Block(int number)
                {
                    if (blocks++ > 0)
                        tmppt = NewBlock(tmppt);
                    int end1 = pos1 - 1, end2 = pos2 - 1;
                    tmppt.Start1 = start1;
                    tmppt.Start2 = start2;
                    tmppt.End1 = end1;
                    tmppt.End2 = end2;
                    tmppt.Korh = 'h';
                    sumscore += score;
                    sumoverlap += end2 - start2 + 1;
                    err.Append("score (").Append(number.ToString(CultureInfo.InvariantCulture)).Append(")= ").Append(MafftGlobals.F(score, 0, 6)).Append('\n')
                        .Append("al1: ").Append(start1.ToString(CultureInfo.InvariantCulture)).Append(" - ").Append(end1.ToString(CultureInfo.InvariantCulture)).Append('\n')
                        .Append("al2: ").Append(start2.ToString(CultureInfo.InvariantCulture)).Append(" - ").Append(end2.ToString(CultureInfo.InvariantCulture)).Append('\n');
                }

                for (int p = 0; _qal[p] != '\0'; p++)
                {
                    char c1 = _qal[p], c2 = _tal[p];
                    err.Append("In in while loop\npt = ").Append(c1).Append(", ").Append(c2).Append(", st=").Append(st.ToString(CultureInfo.InvariantCulture)).Append('\n');
                    if (st == 1 && (c1 == '-' || c2 == '-'))
                    {
                        Block(1);
                        score = 0.0;
                        st = 0;
                    }
                    else if (c1 != '-' && c2 != '-')
                    {
                        if (st == 0)
                        {
                            start1 = pos1;
                            start2 = pos2;
                            st = 1;
                        }

                        score += g.NDis[g.AminoN[c1]][g.AminoN[c2]];
                    }

                    if (c1 != '-')
                        pos1++;
                    if (c2 != '-')
                        pos2++;
                }

                Block(2);
                for (var t = first; t != null; t = t.Next)
                {
                    t.Overlapaa = sumoverlap;
                    t.Opt = sumscore * 5.8 / 600 / sumoverlap;
                }

                return blocks;
            }
        }

        /// <summary><c>ReadFasta34noalign</c> (<c>io.c</c>): the optimised score of every line of the list of the best scores.</summary>
        private static int ReadFasta34Scores(string output, double[] dis)
        {
            var s = new CStream(output);
            var b = new CBuffer(256);
            int count = 0, opt = 0;
            while (!s.Eof)
            {
                b.Gets(s, 255);
                if (!b.Starts("+==========+"))
                    continue;
                int number = MafftGlobals.CAtoi(b.At(12));
                string line = b.At(0);
                int bracket = line.IndexOf(')');
                if (bracket < 0)
                    throw UndefinedBehaviour("a line of the list of fasta34 has no ')': dndblast reads from a null pointer");
                if (new CScanner(line[(bracket + 1)..]).Int(out int read))
                    opt = read;
                if (number < 0 || number >= dis.Length)
                    throw UndefinedBehaviour("the list of fasta34 names a sequence that is not in the library: dndblast writes behind its table");
                dis[number] = opt;
                count++;
            }

            return count;
        }

        /// <summary><c>WriteForFasta</c> (<c>io.c</c>) of the sequences <paramref name="from"/> .. <paramref name="to"/> - 1.</summary>
        private static string FastaText(string[] titles, string[] sequences, int from, int to)
        {
            var sb = new StringBuilder();
            for (int i = from; i < to; i++)
                sb.Append('>').Append(titles[i]).Append('\n').Append(Write1Seq(sequences[i]));
            return sb.ToString();
        }

        /// <summary>
        /// <c>dndblast &lt; infile</c> (<c>dndblast.c</c>): for every sequence <c>blastall</c> against the sequences from the start of its group of ten on (<c>formatdb</c> once per group) - the sums of the scores of the hits decide which
        /// direction of a pair gives its blocks (<c>hat3</c>) - and then <c>fasta34 -z3 -m10 -d0</c> against the sequences from itself on (<c>hat2</c>: the distances of the optimised scores).
        /// </summary>
        internal static Dndfast7Result Dndblast(IReadOnlyList<string> names, IReadOnlyList<string> seqs, IBlastPrograms? blast)
        {
            bool dna = MafftEngine.GuessNucleotide(seqs, new MafftOptions());
            var run = new MafftRun(MafftGlobals.ForDndfast7(dna));
            return run.DndblastCore(names, seqs, blast);
        }

        private Dndfast7Result DndblastCore(IReadOnlyList<string> names, IReadOnlyList<string> seqs, IBlastPrograms? blast)
        {
            int njob = seqs.Count;
            // readData_pointer turns the letters to the case of the kind the program has guessed itself (--nuc / --amino do not reach it); gappick0 drops the gaps
            var residues = seqs.Select(s => s.Replace("-", "", StringComparison.Ordinal)).Select(s => G.Dorp == 'd' ? SequenceCase.ToLowerAscii(s) : SequenceCase.ToUpperAscii(s)).ToArray();
            G.Constants(residues);
            var err = new StringBuilder(G.Log.ToString());
            G.Log.Clear();
            bool dna = G.Dorp == 'd';
            var titles = PairProgramTitles(njob);
            var mtx = SquareScores(njob);
            var localhomtable = LocalHomTable(njob);
            var reader = new BlastM7Reader();
            string database = "";
            Dndfast7Result Failed() => new("", "", err.ToString(), 1, false);
            for (int i = 0; i < njob; i++)
            {
                AlignmentCancellation.ThrowIfRequested();
                var programs = blast ?? throw new NotSupportedException("--blastpair needs the programs formatdb and blastall of NCBI BLAST: supply an implementation of IBlastPrograms in MafftOptions.BlastPrograms or MafftInstallation.Blast.");
                if (i % 10 == 0)
                {
                    database = FastaText(titles, residues, i, njob);
                    err.Append("formatting .. ").Append(programs.FormatDatabase(database, dna)).Append("done.\n");
                }

                var found = programs.Search(database, FastaText(titles, residues, i, i + 1), dna);
                err.Append(found.Stderr);
                if (found.ExitCode != 0)
                {
                    err.Append("error in fasta\n");
                    return Failed();
                }

                int hits;
                try
                {
                    hits = reader.Read(G, found.Stdout, mtx[i], localhomtable[i], err);
                }
                catch (MafftCrashException crash)
                {
                    throw crash.After(err.ToString());
                }

                int expected = njob - i + i % 10;
                if (hits < expected)
                    err.Append("WARNING: count (blast) = ").Append(hits.ToString(CultureInfo.InvariantCulture)).Append(" < ").Append(expected.ToString(CultureInfo.InvariantCulture)).Append('\n');
                err.Append("query : ").Append(MafftGlobals.F(i + 1, 4, 0)).Append(" / ").Append(njob.ToString(CultureInfo.InvariantCulture)).Append('\n');
            }

            err.Append("##### writing hat3\n");
            var hat3 = new StringBuilder();
            long address = 0x55555bf86480;
            for (int i = 0; i < njob; i++)
            {
                for (int j = 0; j < njob; j++)
                {
                    if (i == j || mtx[i][j] == mtx[j][i] && i > j || mtx[j][i] > mtx[i][j])
                        continue;
                    AppendHat3Blocks(hat3, i, j, localhomtable[i][j], ref address);
                }
            }

            for (int i = 0; i < njob; i++)
            {
                AlignmentCancellation.ThrowIfRequested();
                var fa = MafftFasta34.Run(titles[i], residues[i], titles[i..].ToList(), residues[i..].ToList(), dna, false, dna ? 6 : 1);
                err.Append(fa.Err);
                if (fa.ExitCode != 0)
                {
                    err.Append("error in fasta\n");
                    return Failed();
                }

                int res = ReadFasta34Scores(fa.Text, mtx[i]);
                if (res < njob - i)
                {
                    err.Append("count (fasta34 -z 3) = ").Append(res.ToString(CultureInfo.InvariantCulture)).Append('\n');
                    return Failed();
                }

                err.Append("query : ").Append(MafftGlobals.F(i + 1, 4, 0)).Append('\r');
            }

            string hat2 = WriteHat2(PairScoreDistances(mtx), names);
            if (njob == 0)
            {
                // nothing has written the temporary files that the program removes at its end
                string home = Environment.GetEnvironmentVariable("HOME") ?? "";
                foreach (var file in new[] { "query", "data", "fasta" })
                    err.Append("/bin/rm: cannot remove '").Append(home).Append("/tmp/").Append(file).Append("-<pid>': No such file or directory\n");
            }

            AppendPairProgramBanner(err, "dndblast");
            return new Dndfast7Result(hat2, hat3.ToString(), err.ToString(), 0, false);
        }
    }

    #endregion
}
