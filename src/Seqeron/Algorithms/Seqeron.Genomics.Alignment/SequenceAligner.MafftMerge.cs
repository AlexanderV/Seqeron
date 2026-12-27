#pragma warning disable S3626, S3871, S1643, S2325, IDE0052, IDE0051, IDE0059, S127, S3358, S1066, S4487, S1144, CA1823, CS0414, CA1870, S1125, S3776, S107, S138, S1541, S1854
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAligner
{
    #region MAFFT 7.505: --merge (readsubalignmentstable, the constrained UPGMA tree and the subalignment branch of disttbfast / tbfast / dvtditr)

    internal sealed partial class MafftGlobals
    {
        [ThreadStatic]
        private static string? _ambientSubalignmentsTable;

        /// <summary>The text of the file <c>_subalignmentstable</c> of the run in progress on this thread (<c>mafft --merge table</c>; the script copies the file there, the programs read it).</summary>
        internal string? SubalignmentsTableText = _ambientSubalignmentsTable;

        /// <summary><c>-H n</c> (<c>subalignment = 1</c>, <c>subalignmentoffset = n</c>).</summary>
        internal bool Subalignment;
        internal int SubalignmentOffset;

        /// <summary><c>argc</c> of <c>tbfast</c>: it sizes two arrays in front of the buffers of <c>--merge</c> (<see cref="MafftTableHeap"/>).</summary>
        internal int ArgumentCount;

        /// <summary>Makes <paramref name="text"/> the file <c>_subalignmentstable</c> for every program that is started on this thread until the scope is disposed.</summary>
        internal static IDisposable UseSubalignmentsTable(string? text)
        {
            var previous = _ambientSubalignmentsTable;
            _ambientSubalignmentsTable = text;
            return new Scope(() => _ambientSubalignmentsTable = previous);
        }
    }

    /// <summary>
    /// The heap of a program that reads the table of <c>--merge</c>, as far as <c>readsubalignmentstable</c> looks into it: <c>tab01[p]</c> of a number above the number of sequences. The programs
    /// of the installed package (mafft 7.505-1, glibc) allocate the same blocks in the same order in every run, so the word the program reads is zero or not zero, or lies behind the end of the
    /// heap, in every run alike. Positions are relative to the data of the first line buffer (<c>line</c>, 1 000 000 bytes), whose place <c>tab01</c> and the tables of the groups take when it
    /// has been freed.
    /// </summary>
    internal sealed class MafftTableHeap
    {
        private const long Page = 4096;
        private const long TopPad = 128 * 1024;
        private const long FirstArena = 33 * Page;   // the first sbrk of glibc
        private const long ThreadCache = 656;        // tcache_perthread_struct, the first chunk of the heap
        private const long FileStruct = 472;         // FILE of fopen
        private const long IoBuffer = 4096;          // the buffer of a stream
        private const long GetcBuffer = 5000001;     // the temporary line of getnumlen / readData, the largest block: it sets the end of the heap
        private const long LineBuffer = 1000000;     // line of readsubalignmentstable
        private const int NameBytes = 256;           // B

        private readonly List<long> _sizeWords = new();
        private readonly string _program;
        private long _next = ThreadCache;
        private long _end = FirstArena;

        private MafftTableHeap(string program) => _program = program;

        private bool DirectionProgram => _program == "setdirection";

        internal static long Chunk(long request) => Math.Max(32, (request + 8 + 15) / 16 * 16);

        /// <summary><c>disttbfast</c> (and <c>dvtditr</c>, which runs only behind a program that has read the same table without stopping): the buffer of standard input.</summary>
        internal static MafftTableHeap Disttbfast()
        {
            var h = new MafftTableHeap("disttbfast");
            h.Allocate(IoBuffer);
            h.Temporary(GetcBuffer);
            return h;
        }

        /// <summary><c>tbfast</c>: the two arrays of <c>argc</c> pointers of <c>main</c> and the buffer of standard input.</summary>
        internal static MafftTableHeap Tbfast(int argumentCount)
        {
            var h = new MafftTableHeap("tbfast");
            h.Allocate(8L * argumentCount);
            h.Allocate(8L * argumentCount);
            h.Allocate(IoBuffer);
            h.Temporary(GetcBuffer);
            return h;
        }

        /// <summary><c>setdirection</c>: the streams of the two input files, then the arrays of the sequences and names (their sizes move the line buffer).</summary>
        internal static MafftTableHeap SetDirection(int nseq, int longest, bool reversed)
        {
            var h = new MafftTableHeap("setdirection");
            h.Allocate(FileStruct);
            h.Allocate(FileStruct);
            h.Allocate(IoBuffer);
            h.Temporary(GetcBuffer);
            h.Allocate(8L * (nseq + 1));                 // seq
            for (int i = 0; i < nseq; i++)
                h.Allocate(longest + 1L);
            h.Allocate(Math.Max(NameBytes, longest) + 1L); // tmpseq
            h.Allocate(8L * (nseq + 1));                 // name
            for (int i = 0; i < nseq; i++)
                h.Allocate(NameBytes + 1L);
            h.Allocate(4L * nseq);                       // nlen
            h.Allocate(4L * nseq);                       // directions
            h.Temporary(GetcBuffer);
            h.Allocate(IoBuffer);
            if (reversed)
                h.Allocate(128L); // the table of complementary letters that creverse builds at its first call
            return h;
        }

        /// <summary>A block that stays allocated.</summary>
        private void Allocate(long request)
        {
            Grow(Chunk(request));
            _next += Chunk(request);
        }

        /// <summary>A block that is freed at once and merges with the top again: the size word of the top that was split off behind it stays in the memory.</summary>
        private void Temporary(long request)
        {
            Grow(Chunk(request));
            _sizeWords.Add(_next + Chunk(request) + 8);
        }

        private void Grow(long chunk)
        {
            if (_end - _next >= chunk + 32)
                return;
            long need = chunk + TopPad + 32 - (_end - _next);
            _end += (need + Page - 1) / Page * Page;
        }

        /// <summary>Whether the word <c>tab01[p]</c> (<paramref name="p"/> at or above <paramref name="slots"/>, the last one of the block) is not zero; the program is killed when it lies behind the heap.</summary>
        internal bool Word(int p, int slots, int nsub, int maxmem, int nseq, List<string> lines, int current)
        {
            // what the table has allocated in front of tab01: subtable, (insubtable,) preservegaps, (subalnpt)
            long table = Chunk(8L * (nsub + 1)) + nsub * Chunk(4L * (maxmem + 1)) + Chunk(4L * nseq);
            if (!DirectionProgram)
                table += Chunk(4L * nseq) + Chunk(8L * (nsub + 1)) + nsub * Chunk(8L * (maxmem + 1));
            long line = _next + 16;
            long offset = table + 4L * p;
            if (offset + 4 > _end - line)
                throw new MafftCrashException(_program, exitCode: DirectionProgram ? 139 : 1); // the script ends setdirection's line with "|| exit"
            long behind = (long)p - slots;
            if (behind < 1038)
            {
                // the chunk behind tab01 is the buffer of the table's stream: its size word, the pointers of the free chunk it was cut from, the text of the file, the size word and pointers behind it
                long length = lines.Sum(x => (long)Encoding.UTF8.GetByteCount(x));
                long textWords = length >= IoBuffer ? IoBuffer / 4 : (length + 3) / 4;
                return behind == 0 || behind is >= 2 and < 10 || behind == 1028 || behind >= 2 && behind < 2 + textWords
                    || behind is >= 1030 and < 1034 || behind is >= 1026 and < 1028 && Text(lines, lines.Count, offset);
            }

            if (offset < LineBuffer)
                return Text(lines, lines.Count, offset);                                     // what the first pass read into its line buffer
            long stream = offset - LineBuffer;
            if (stream < Chunk(FileStruct) + 16)
                return StreamWords.Contains((int)stream);                                    // the FILE of the table's stream
            long second = stream - Chunk(FileStruct) - 16;
            if (second < LineBuffer)
                return Text(lines, current + 1, second);                                     // the line buffer of the second pass
            return offset == 2 * (LineBuffer + 16) + Chunk(FileStruct) - 8                   // the size word of the top chunk
                || _sizeWords.Contains(line + offset);
        }

        /// <summary>The offsets in the FILE of an open read stream (from the chunk header in front of it) whose words are not zero: flags, pointers, file number, offset, mode, function table.</summary>
        private static readonly HashSet<int> StreamWords =
        [
            0, 8, 16, 20, 24, 28, 32, 36, 40, 44, 48, 52, 56, 60, 64, 68, 72, 76, 80, 84, 120, 124, 128, 152, 156, 160, 164, 176, 180, 208, 232, 236, 480, 484, 488,
        ];

        /// <summary>Whether the four bytes at <paramref name="offset"/> of an fgets buffer that the first <paramref name="count"/> lines were read into, one over the other, are not all zero.</summary>
        private static bool Text(List<string> lines, int count, long offset)
        {
            var bytes = new byte[count][];
            for (long k = offset; k < offset + 4; k++)
            {
                for (int i = count - 1; i >= 0; i--)
                {
                    byte[] line = bytes[i] ??= Encoding.UTF8.GetBytes(lines[i]);
                    if (k < line.Length)
                    {
                        if (line[k] != 0)
                            return true;
                        break;
                    }

                    if (k == line.Length)
                        break; // the NUL that fgets writes
                }
            }

            return false;
        }
    }

    /// <summary>The subalignments of <c>--merge</c>: the sequences (0-based) of every group, whether the group keeps the columns that only gaps have (<c>preservegaps</c>, a negative number in the table), and the size of the largest group.</summary>
    internal sealed record MafftSubalignments(List<int[]> Groups, List<bool> PreserveGaps, int MaxMem);

    internal sealed partial class MafftRun
    {
        /// <summary><c>atoi</c> of the C library applied to the text that starts at <paramref name="start"/> (leading blanks, a sign, digits; 0 when there are none).</summary>
        private static int AtoiAt(string s, int start) => MafftGlobals.CAtoi(s[start..]);

        /// <summary><c>countspace</c> (<c>io.c</c>): the number of numbers on a line of the table; a token that does not start with a number stops the program.</summary>
        private static int CountSpace(string line)
        {
            int v = 0;
            char status = 's';
            for (int p = 0; p < line.Length; p++)
            {
                char c = line[p];
                if (c == ' ' || c == '\t')
                {
                    status = 's';
                }
                else if (status == 's')
                {
                    if (c == '\n' || c == '#')
                        break;
                    v++;
                    status = 'n';
                    if (AtoiAt(line, p) == 0)
                        throw new MafftProgramFailureException("Format error? Sequences should be specified as 1, 2, 3...\n");
                }
            }
            return v;
        }

        /// <summary><c>readasubalignment</c> (<c>io.c</c>): the numbers of one line, 0-based; a negative number turns <c>preservegaps</c> on.</summary>
        private static List<int> ReadASubalignment(string line, out bool preserveGaps)
        {
            var t = new List<int>();
            preserveGaps = false;
            char status = 's';
            for (int p = 0; p < line.Length; p++)
            {
                char c = line[p];
                if (c == ' ' || c == '\t')
                {
                    status = 's';
                }
                else if (status == 's')
                {
                    if (c == '\n' || c == '#')
                        break;
                    status = 'n';
                    int v = AtoiAt(line, p);
                    if (v == 0)
                        throw new MafftProgramFailureException("Format error? Sequences must be specified as 1, 2, 3...\n");
                    if (v < 0)
                        preserveGaps = true;
                    t.Add(unchecked((v < 0 ? -v : v) - 1)); // abs() of the C library: -2147483648 stays, and minus one is 2147483647
                }
            }
            return t;
        }

        /// <summary>
        /// <c>readsubalignmentstable</c> (<c>io.c</c>), both passes: the lines of the file <c>_subalignmentstable</c> that start with a number (comment lines and lines that <c>atoi</c> reads as 0 are
        /// skipped) are the groups. The second pass stops for a number that is not a sequence number, a sequence in two groups and a number above the number of sequences. The program reads
        /// <c>tab01[p]</c> before it tests <c>p</c>: for a number above the number of sequences the word it reads is in the unused end of the allocated block (zero) or in the heap behind it
        /// (<see cref="MafftTableHeap"/>), and the message is "appears in different groups" when that word is not zero, "does not exist" when it is zero, and the program is killed
        /// (segmentation fault) when the word lies behind the end of the heap.
        /// </summary>
        private MafftSubalignments ReadSubalignmentsTable(int nseq, MafftTableHeap heap)
        {
            string? text = G.SubalignmentsTableText;
            if (text == null)
                throw new MafftProgramFailureException("Cannot open _subalignmentstable\n");
            var lines = new List<string>();
            foreach (string raw in SplitFgetsLines(text, 999999))
            {
                if (raw.Length == 0 || raw[^1] != '\n')
                    throw new MafftProgramFailureException("too long line? \n");
                lines.Add(raw);
            }
            int nsub = 0, maxmem = 0;
            foreach (string line in lines)
            {
                if (line[0] == '#' || AtoiAt(line, 0) == 0)
                    continue;
                int nmem = CountSpace(line);
                maxmem = Math.Max(maxmem, nmem);
                nsub++;
            }
            Report("nsubalignments = " + nsub.ToString(CultureInfo.InvariantCulture) + "\nmaxmem = " + maxmem.ToString(CultureInfo.InvariantCulture) + "\n");
            // calloc( nseq, sizeof( int ) ): the block has room for the slots that glibc's chunk rounding leaves
            int slots = (int)((MafftTableHeap.Chunk(4L * nseq) - 8) / 4);
            var tab01 = new bool[slots];
            var groups = new List<int[]>();
            var preserve = new List<bool>();
            for (int l = 0; l < lines.Count; l++)
            {
                string line = lines[l];
                if (line[0] == '#' || AtoiAt(line, 0) == 0)
                    continue;
                var members = ReadASubalignment(line, out bool pg);
                foreach (int p in members)
                {
                    bool taken = p < slots ? tab01[p] : heap.Word(p, slots, nsub, maxmem, nseq, lines, l);
                    if (taken)
                        throw new MafftProgramFailureException("\nSequence " + unchecked(p + 1).ToString(CultureInfo.InvariantCulture) + " appears in different groups.\nHierarchical grouping is not supported.\n\n");
                    if (p < slots)
                        tab01[p] = true;
                    if (p > nseq - 1)
                        throw new MafftProgramFailureException("Sequence " + unchecked(p + 1).ToString(CultureInfo.InvariantCulture) + " does not exist in the input sequence file.\n");
                }
                groups.Add(members.ToArray());
                preserve.Add(pg);
            }
            return new MafftSubalignments(groups, preserve, maxmem);
        }

        /// <summary><c>fgets( line, linelen - 1, fp )</c> over the whole text: each piece holds at most <paramref name="linelen"/> - 2 characters, a piece that ends without a newline is a piece that was cut.</summary>
        private static IEnumerable<string> SplitFgetsLines(string text, int linelen)
        {
            int pos = 0;
            while (pos < text.Length)
            {
                int nl = text.IndexOf('\n', pos);
                int end = nl < 0 ? text.Length : nl + 1;
                int take = Math.Min(end - pos, linelen - 2);
                yield return text.Substring(pos, take);
                pos += take;
            }
        }

        /// <summary><c>increaseintergroupdistanceshalfmtx</c> (<c>mltaln9.c</c>): the distances between a member of a group and a sequence outside it are raised to the largest distance inside the group, so that the group is joined first.</summary>
        private void IncreaseInterGroupDistances(double[][] eff, MafftSubalignments subs, int nseq)
        {
            int nwarned = 0;
            var tft = new bool[nseq];
            var others = new List<int>();
            Report("\n");
            for (int i = 0; i < subs.Groups.Count; i++)
            {
                var g = subs.Groups[i];
                if (g.Length < 2)
                    continue;
                Array.Clear(tft);
                foreach (int s in g)
                    tft[s] = true;
                others.Clear();
                for (int m = 0; m < nseq; m++)
                    if (!tft[m])
                        others.Add(m);
                double maxdist = 0.0;
                for (int m = 1; m < g.Length; m++)
                {
                    for (int k = 0; k < m; k++)
                    {
                        int s2 = g[m], s1 = g[k];
                        int sl = s2 > s1 ? s2 : s1, ss = s2 > s1 ? s1 : s2;
                        double dtmp = eff[ss][sl - ss];
                        if (dtmp > maxdist)
                            maxdist = dtmp;
                    }
                }
                foreach (int s2 in g)
                {
                    foreach (int s1 in others)
                    {
                        int sl = s2 > s1 ? s2 : s1, ss = s2 > s1 ? s1 : s2;
                        if (eff[ss][sl - ss] < maxdist)
                        {
                            if (eff[ss][sl - ss] < 0.5 && nwarned++ < 100)
                                Report("# Sequences " + (s2 + 1).ToString(CultureInfo.InvariantCulture) + " and " + (s1 + 1).ToString(CultureInfo.InvariantCulture) + " seem to be closely related, but are not in the same sub MSA (" + (i + 1).ToString(CultureInfo.InvariantCulture) + ") in your setting.\n");
                            eff[ss][sl - ss] = maxdist;
                        }
                    }
                }
            }
            if (nwarned > 100)
                Report("# Sequenc.... (more pairs)\n");
        }

        /// <summary>
        /// <c>fixed_supg_double_realloc_nobk_halfmtx_treeout_constrained</c> (disttbfast, tbfast) and <c>fixed_supg_double_treeout_constrained</c> (dvtditr): the UPGMA tree of the half matrix <paramref name="eff"/> in which every subalignment is
        /// a monophyletic group: a join that would break a group is marked inconsistent and the closest consistent pair is taken (<c>inconsistent</c>, <c>inconsistentpairlist</c>). The groups keep their full membership in
        /// <paramref name="topol0"/> / <paramref name="topol1"/>; the file <c>infile.tree</c> is always written.
        /// </summary>
        private void ConstrainedSupg(int nseq, double[][] eff, int[][] topol0, int[][] topol1, double[][] len, Treedep[] dep, MafftSubalignments subs, IReadOnlyList<string> treeNames)
        {
            IncreaseInterGroupDistances(eff, subs, nseq);
            double sueff1 = 1 - G.SueffGlobal;
            double sueff05 = G.SueffGlobal * 0.5;
            Func<double, double, double> cluster = G.TreeMethod switch
            {
                'X' => (d1, d2) => Math.Min(d1, d2) * sueff1 + (d1 + d2) * sueff05,
                'E' => (d1, d2) => (d1 + d2) * 0.5,
                'q' => (d1, d2) => Math.Min(d1, d2),
                _ => throw new MafftProgramFailureException("Unknown treemethod, " + G.TreeMethod + "\n"),
            };
            var tree = new string[nseq];
            for (int i = 0; i < nseq; i++)
                tree[i] = "\n" + (i + 1).ToString(CultureInfo.InvariantCulture) + "_" + TreeLabel(treeNames[i]) + "\n";
            var next = new int[nseq];
            var prev = new int[nseq];
            for (int i = 0; i < nseq; i++)
            {
                next[i] = i + 1;
                prev[i] = i - 1;
            }
            next[nseq - 1] = -1;
            var hist = new int[nseq];
            var tmptmplen = new double[nseq];
            var nmemar = new int[nseq];
            var mindisfrom = new double[nseq];
            var nearest = new int[nseq];
            var inconsistent = new bool[nseq, nseq];
            var inconsistentPairs = new List<(int, int)>();
            int maxInconsistentPairs = 1;
            var warned = new bool[subs.Groups.Count];
            for (int i = 0; i < nseq; i++)
                SetNearest(eff, next, mindisfrom, nearest, i);
            for (int i = 0; i < nseq; i++)
            {
                tmptmplen[i] = 0.0;
                hist[i] = -1;
                nmemar[i] = 1;
            }
            Report("\n");
            int im = -1, jm = -1;
            double minscore = 999.9;
            string treetmp = "";
            for (int k = 0; k < nseq - 1; k++)
            {
                if (k % 10 == 0)
                    Report("\r" + MafftGlobals.D5(k) + " / " + nseq);
                foreach (var (a, b) in inconsistentPairs)
                    inconsistent[a, b] = false;
                inconsistentPairs.Clear();
                bool firsttime = true;
                while (true)
                {
                    if (firsttime)
                    {
                        firsttime = false;
                        minscore = 999.9;
                        for (int a = 0; next[a] != -1; a = next[a])
                        {
                            if (mindisfrom[a] < minscore)
                            {
                                im = a;
                                minscore = mindisfrom[a];
                            }
                        }
                        jm = nearest[im];
                        if (jm < im)
                            (im, jm) = (jm, im);
                    }
                    else
                    {
                        minscore = 999.9;
                        for (int a = 0; next[a] != -1; a = next[a])
                        {
                            int i = a;
                            for (int b = next[a]; b != -1; b = next[b])
                            {
                                int j = b;
                                double d;
                                if (!inconsistent[i, j] && (d = eff[i][j - i]) < minscore)
                                {
                                    minscore = d;
                                    im = i;
                                    jm = j;
                                }
                            }
                            for (int b = 0; b != -1 && b != i; b = next[b])
                            {
                                int j = b;
                                double d;
                                if (!inconsistent[j, i] && (d = eff[j][i - j]) < minscore)
                                {
                                    minscore = d;
                                    im = j;
                                    jm = i;
                                }
                            }
                        }
                    }
                    bool allinconsistent = true;
                    for (int a = 0; next[a] != -1 && allinconsistent; a = next[a])
                        for (int b = next[a]; b != -1; b = next[b])
                            if (!inconsistent[a, b])
                            {
                                allinconsistent = false;
                                break;
                            }
                    if (allinconsistent)
                        throw new MafftProgramFailureException("\n\n\nPlease check whether the grouping is possible.\n\n\n");
                    var testtopol = new List<int>();
                    int prevnode = hist[im];
                    if (prevnode == -1)
                    {
                        testtopol.Add(im);
                    }
                    else
                    {
                        testtopol.AddRange(topol0[prevnode]);
                        testtopol.AddRange(topol1[prevnode]);
                    }
                    prevnode = hist[jm];
                    if (prevnode == -1)
                    {
                        testtopol.Add(jm);
                    }
                    else
                    {
                        testtopol.AddRange(topol0[prevnode]);
                        testtopol.AddRange(topol1[prevnode]);
                    }
                    int gi;
                    for (gi = 0; gi < subs.Groups.Count; gi++)
                    {
                        var grp = subs.Groups[gi];
                        if (grp.Any(testtopol.Contains))
                        {
                            if (!testtopol.All(grp.Contains) && !grp.All(testtopol.Contains))
                            {
                                if (!warned[gi])
                                {
                                    warned[gi] = true;
                                    Report("\n###################################################################\n# WARNING: Group " + (gi + 1).ToString(CultureInfo.InvariantCulture) + " is forced to be a monophyletic cluster.\n###################################################################\n");
                                }
                                inconsistent[im, jm] = true;
                                if (maxInconsistentPairs < inconsistentPairs.Count + 1)
                                {
                                    maxInconsistentPairs = inconsistentPairs.Count + 1;
                                    Report("Reallocated inconsistentpairlist, size=" + maxInconsistentPairs.ToString(CultureInfo.InvariantCulture) + "\n");
                                }
                                inconsistentPairs.Add((im, jm));
                                break;
                            }
                        }
                    }
                    if (gi == subs.Groups.Count)
                        break;
                }
                int pn = hist[im];
                dep[k].Child0 = pn;
                int nmemim = nmemar[im];
                topol0[k] = GroupMembers(pn, im, topol0, topol1, true);
                pn = hist[jm];
                dep[k].Child1 = pn;
                int nmemjm = nmemar[jm];
                topol1[k] = GroupMembers(pn, jm, topol0, topol1, true);
                minscore *= 0.5;
                len[k][0] = minscore - tmptmplen[im];
                len[k][1] = minscore - tmptmplen[jm];
                if (len[k][0] < 0.0)
                    len[k][0] = 0.0;
                if (len[k][1] < 0.0)
                    len[k][1] = 0.0;
                dep[k].DistFromTip = minscore;
                tmptmplen[im] = minscore;
                hist[im] = k;
                nmemar[im] = nmemim + nmemjm;
                mindisfrom[im] = 999.9;
                eff[im][jm - im] = 999.9;
                for (int a = 0; a != -1; a = next[a])
                {
                    int i = a;
                    if (i != im && i != jm)
                    {
                        int miniim, maxiim, minijm, maxijm;
                        if (i < im)
                        {
                            miniim = i; maxiim = im; minijm = i; maxijm = jm;
                        }
                        else if (i < jm)
                        {
                            miniim = im; maxiim = i; minijm = i; maxijm = jm;
                        }
                        else
                        {
                            miniim = im; maxiim = i; minijm = jm; maxijm = i;
                        }
                        double eff0 = eff[miniim][maxiim - miniim];
                        double eff1 = eff[minijm][maxijm - minijm];
                        double tmpdouble = eff[miniim][maxiim - miniim] = cluster(eff0, eff1);
                        if (tmpdouble < mindisfrom[i])
                        {
                            mindisfrom[i] = tmpdouble;
                            nearest[i] = im;
                        }
                        if (tmpdouble < mindisfrom[im])
                        {
                            mindisfrom[im] = tmpdouble;
                            nearest[im] = i;
                        }
                        if (nearest[i] == jm)
                            nearest[i] = im;
                    }
                }
                treetmp = "(" + tree[im] + ":" + MafftGlobals.F(len[k][0], 7, 5) + "," + tree[jm] + ":" + MafftGlobals.F(len[k][1], 7, 5) + ")";
                tree[im] = treetmp;
                tree[jm] = null!;
                int acjmprev = prev[jm];
                int acjmnext = next[jm];
                next[acjmprev] = acjmnext;
                if (acjmnext != -1)
                    prev[acjmnext] = acjmprev;
                for (int a = 0; a != -1; a = next[a])
                {
                    int i = a;
                    if (nearest[i] == im)
                    {
                        int miniim = i < im ? i : im, maxiim = i < im ? im : i;
                        if (eff[miniim][maxiim - miniim] > mindisfrom[i])
                            SetNearest(eff, next, mindisfrom, nearest, i);
                    }
                }
            }
            TreeFile = treetmp + ";\n";
        }

        /// <summary>The file <c>GuideTree</c> that <c>cp infile.tree GuideTree</c> made (null when it failed or was not run).</summary>
        internal string? GuideTreeCopy;

        private static bool IncludeMemberOf(int[] mem, int[] cand) => mem.All(cand.Contains);

        private static bool SameMemberAs(int[] mem, int[] cand) => mem.Length == cand.Length && mem.All(cand.Contains);

        /// <summary>
        /// The <c>else if( subalignment )</c> branch of <c>main</c> of <c>disttbfast.c</c> / <c>tbfast.c</c> (<c>--merge</c>): every step of the tree is aligned ('a') except the steps inside a subalignment ('n'); a subalignment must consist of
        /// equally long rows and be a group of the tree. The rows of the subalignments keep their columns (minus the columns of gaps only unless <c>preservegaps</c>), the other rows lose their gaps.
        /// Returns null when disttbfast stops after its message (<c>goto chudan</c>, exit status 0); <paramref name="tbfastMessages"/> makes the messages those of tbfast, which stops with <c>exit( 1 )</c>.
        /// </summary>
        private MafftAddState? PrepareMerge(int njob, string[] seq, string[] bseq, int[][] topol0, int[][] topol1, MafftSubalignments subs, IReadOnlyList<string> names, bool tbfastMessages)
        {
            var mergeoralign = new char[njob - 1];
            Array.Fill(mergeoralign, 'a');
            var insubtable = new bool[njob];
            string Nm(int i) => FormatNamePrefix(names[i].Length > 0 ? names[i][1..] : "", 10);
            string OffsetNote()
            {
                int off = G.SubalignmentOffset;
                if (off == 0)
                    return "";
                string o = off.ToString(CultureInfo.InvariantCulture);
                return "#\n# You specified seed alignment(s) consisting of " + o + " sequences.\n# In this case, the rule of numbering is:\n#   The aligned seed sequences are numbered as 1 .. " + o + "\n#   The input sequences to be aligned are numbered as "
                    + (off + 1).ToString(CultureInfo.InvariantCulture) + " .. " + (off + njob).ToString(CultureInfo.InvariantCulture) + "\n";
            }
            for (int i = 0; i < subs.Groups.Count; i++)
            {
                var sub = subs.Groups[i];
                Report("Checking subalignment " + (i + 1).ToString(CultureInfo.InvariantCulture) + ":\n");
                int alignmentlength = seq[sub[0]].Length;
                foreach (int m in sub)
                {
                    if (m >= njob)
                        throw new MafftProgramFailureException("No such sequence, " + (m + 1).ToString(CultureInfo.InvariantCulture) + ".\n");
                    if (seq[m].Length != alignmentlength)
                    {
                        string text = "\n###############################################################################\n# ERROR!\n# Subalignment " + (i + 1).ToString(CultureInfo.InvariantCulture) + " must be aligned.\n# Please check the alignment lengths of following sequences.\n#\n"
                            + "# " + (sub[0] + 1).ToString(CultureInfo.InvariantCulture) + ". " + Nm(sub[0]) + " -> " + alignmentlength.ToString(CultureInfo.InvariantCulture) + " letters (including gaps)\n"
                            + "# " + (m + 1).ToString(CultureInfo.InvariantCulture) + ". " + Nm(m) + " -> " + seq[m].Length.ToString(CultureInfo.InvariantCulture) + " letters (including gaps)\n#\n"
                            + "# See http://mafft.cbrc.jp/alignment/software/merge.html for details.\n" + OffsetNote()
                            + "###############################################################################\n\n";
                        if (tbfastMessages)
                            throw new MafftProgramFailureException(text);
                        Report(text);
                        return null;
                    }
                    insubtable[m] = true;
                }
                for (int j = 0; j < njob - 1; j++)
                    if (IncludeMemberOf(topol0[j], sub) && IncludeMemberOf(topol1[j], sub))
                        mergeoralign[j] = 'n';
                bool found = false;
                for (int j = 0; j < njob - 1; j++)
                {
                    if (SameMemberAs(topol0[j], sub) || SameMemberAs(topol1[j], sub))
                    {
                        found = true;
                        Report(" -> OK\n");
                        break;
                    }
                }
                if (!found)
                {
                    // system( "cp infile.tree GuideTree" ): the copy fails (and says so on the standard error of the program) when no program has written the tree file
                    string cpMessage = TreeFile != null ? "" : "cp: cannot stat 'infile.tree': No such file or directory\n";
                    Report(cpMessage);
                    GuideTreeCopy = TreeFile;
                    string text = "\n###############################################################################\n# ERROR!\n# Subalignment " + (i + 1).ToString(CultureInfo.InvariantCulture)
                        + (tbfastMessages ? " does not form a monophyletic cluster\n" : " does not seem to form a monophyletic cluster\n")
                        + "# in the guide tree ('GuideTree' in this directory) internally computed.\n# If you really want to use this subalignment, pelase give a tree with --treein \n# http://mafft.cbrc.jp/alignment/software/treein.html\n# http://mafft.cbrc.jp/alignment/software/merge.html\n"
                        + OffsetNote() + "############################################################################### \n\n";
                    if (tbfastMessages)
                        throw new MafftProgramFailureException(text);
                    Report(text);
                    return null;
                }
            }
            for (int i = 0; i < njob; i++)
                bseq[i] = insubtable[i] ? seq[i] : seq[i].Replace("-", "", StringComparison.Ordinal);
            for (int i = 0; i < subs.Groups.Count; i++)
            {
                var rows = subs.Groups[i].Select(m => bseq[m]).ToArray();
                if (!subs.PreserveGaps[i])
                    CommonGapPickN(rows.Length, rows);
                for (int j = 0; j < rows.Length; j++)
                    bseq[subs.Groups[i][j]] = rows[j];
            }
            var alreadyAligned = new bool[njob];
            return new MafftAddState(mergeoralign, alreadyAligned);
        }

        /// <summary><c>%-10.10s</c>: at most ten characters, padded with blanks to ten.</summary>
        private static string FormatNamePrefix(string s, int width) => (s.Length > width ? s[..width] : s).PadRight(width);
    }

    #endregion
}
