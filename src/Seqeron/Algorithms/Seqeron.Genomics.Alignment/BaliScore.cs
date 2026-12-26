using System.Globalization;
using System.Text;
using System.Xml;

namespace Seqeron.Genomics.Alignment;

// B09 WP116 (R15-16): the scores of the BAliBASE scoring program bali_score (J. D. Thompson, F. Plewniak & O. Poch, Bioinformatics 15:87, 1999; Nucleic Acids Res. 27:2682, 1999), written for this project after
// the behaviour of version 3.01 (SP and TC, BAliBASE 3) and version 4.0 "rv100" (column score CS of the core blocks, with the bali_score_reliable and bali_score_block forms). The distributions state no licence
// (docs/Validation/review-2026-09/LICENSES.md section 5); no code or text of them is copied into this repository. Standard output and error messages are those of the programs.

/// <summary>The result of <see cref="BaliScore.Score"/> (bali_score 3.01).</summary>
/// <param name="SumOfPairs">SP score (printed with 3 decimals).</param>
/// <param name="TotalColumn">TC score: the program truncates it to whole percents.</param>
/// <param name="CoreBlocks">True when the core blocks of the XML reference were used; false when all columns with few gaps were used.</param>
/// <param name="Stdout">The program's standard output.</param>
public sealed record BaliScoreResult(double SumOfPairs, double TotalColumn, bool CoreBlocks, string Stdout);

/// <summary>Which program of bali_score 4.0 <see cref="BaliScore.ColumnScore"/> runs.</summary>
public enum BaliColumnScoreMode
{
    /// <summary><c>bali_score</c>: the column score over all core blocks.</summary>
    Overall,

    /// <summary><c>bali_score_reliable</c>: sequences with a SEQERR feature take no part.</summary>
    Reliable,

    /// <summary><c>bali_score_block</c>: one line per core block (BCS) and no overall line.</summary>
    Blocks,
}

/// <summary>One core block as <c>bali_score_block</c> reports it.</summary>
/// <param name="Index">Block number (the colour of the BLOCK features).</param>
/// <param name="FirstSequence">Name of the first sequence that has the block.</param>
/// <param name="StartColumn">First reference column (0-based).</param>
/// <param name="EndColumn">Last reference column (0-based, inclusive).</param>
/// <param name="Length">Length of the block feature in residues.</param>
/// <param name="PercentSequences">Share of the sequences that have the block, in percent.</param>
/// <param name="MeanDistance">Column conservation of the block from the Gonnet PAM250 distances (1 = identical columns).</param>
/// <param name="PercentDisorder">Share of the block predicted disordered (DISORDER features), in percent.</param>
/// <param name="ColumnScore">Column score of the block.</param>
public sealed record BaliScoreBlock(int Index, string FirstSequence, int StartColumn, int EndColumn, int Length, int PercentSequences, double MeanDistance, int PercentDisorder, double ColumnScore);

/// <summary>The result of <see cref="BaliScore.ColumnScore"/> (bali_score 4.0).</summary>
/// <param name="ColumnScore">CS over all scored blocks (the program prints it, except in <see cref="BaliColumnScoreMode.Blocks"/>).</param>
/// <param name="Blocks">The scored core blocks.</param>
/// <param name="Stdout">The program's standard output.</param>
public sealed record BaliColumnScoreResult(double ColumnScore, IReadOnlyList<BaliScoreBlock> Blocks, string Stdout);

/// <summary>The BAliBASE alignment scoring programs <c>bali_score</c> 3.01 and 4.0.</summary>
public static class BaliScore
{
    private const int LineSize = 10025;       // fgets (line, MAXLINE + 1) with MAXLINE 10024
    private const int NameLimit = 30;         // MAXNAMES

    /// <summary>
    /// <c>bali_score ref_aln test_aln [-v]</c> of version 3.01. The reference is BAliBASE XML or GCG MSF, the test alignment MSF; sequences are paired by name without case. With core blocks ("coreblock" column
    /// score of the XML file) only these columns count; else the columns with fewer than 20 % gaps (at least one), weighted by their residues.
    /// </summary>
    /// <param name="reference">Text of the reference alignment.</param>
    /// <param name="test">Text of the alignment to score (MSF).</param>
    /// <param name="referenceName">The reference file name the output names.</param>
    /// <param name="testName">The test file name the output names.</param>
    /// <param name="verbose">The program's <c>-v</c> listing of the test alignment with the column results.</param>
    /// <param name="cancellationToken">Cancels the computation.</param>
    /// <returns>SP, TC and the standard output.</returns>
    /// <exception cref="ArgumentException">An input the program refuses; the message is the program's.</exception>
    public static BaliScoreResult Score(string reference, string test, string referenceName = "ref_aln", string testName = "test_aln", bool verbose = false, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(test);
        ArgumentNullException.ThrowIfNull(referenceName);
        ArgumentNullException.ThrowIfNull(testName);
        var output = new StringBuilder();
        var refLines = Lines(reference);
        int format = 0;       // 1 = XML, 2 = GCG
        foreach (string line in refLines)
        {
            if (line.StartsWith("<?xml", StringComparison.Ordinal))
            {
                output.Append("Using XML format reference alignment\n");
                format = 1;
                break;
            }

            if (line.StartsWith("//", StringComparison.Ordinal))
            {
                output.Append("Using GCG format reference alignment\n");
                format = 2;
                break;
            }
        }

        BaliAlignment refAln;
        bool coreMethod = false;
        if (format == 1)
        {
            refAln = ReadXml(reference);
            coreMethod = true;
        }
        else if (format == 2 && CountMsf(refLines) is var refCount && refCount > 0)
        {
            refAln = new BaliAlignment(ReadMsf301(refLines, refCount));
        }
        else
        {
            throw new ArgumentException($"Error: no sequences in {referenceName}");
        }

        int nref = refAln.Sequences.Count;
        if (nref == 0)
            throw new ArgumentException($"Error: no sequences in {referenceName}");
        var testLines = Lines(test);
        int ntest = CountMsf(testLines);
        if (ntest == 0)
            throw new ArgumentException($"Error: no sequences in {testName}");
        var testAln = ReadMsf301(testLines, ntest);
        if (ntest != nref)
            throw new ArgumentException($"Error: {nref} sequences in {referenceName} and {ntest} in {testName}");

        var seqs = refAln.Sequences;
        var xref = new int[ntest];
        Array.Fill(xref, -1);
        for (int i = 0; i < nref; i++)
        {
            int j = testAln.FindIndex(s => string.Equals(s.Name, seqs[i].Name, StringComparison.OrdinalIgnoreCase));
            if (j < 0)
                throw new ArgumentException($"Error: sequence {seqs[i].Name} not found in test aln {testName}");
            xref[j] = i;
        }

        output.Append("\nComparing test alignment in ").Append(testName).Append("\nwith reference alignment in ").Append(referenceName).Append('\n');
        int refmax = seqs.Max(s => s.Data.Length);
        int maxlen = testAln.Max(s => s.Data.Length);
        var weight = new int[refmax];
        if (coreMethod)
        {
            var core = refAln.ColumnScores.FirstOrDefault(c => c.Name == "coreblock");
            if (core is null)
            {
                output.Append("Warning: no core blocks in XML reference alignment, using all columns\n");
                coreMethod = false;
            }
            else
            {
                for (int i = 0; i < Math.Min(core.Length, refmax); i++)
                    weight[i] = i < core.Data.Count && core.Data[i] == 1 ? nref : 0;
            }
        }

        if (!coreMethod)
        {
            int cutoff = (int)((float)nref * 20.0 / 100.0);
            if (cutoff < 1)
                cutoff = 1;
            for (int i = 0; i < refmax; i++)
            {
                int gaps = seqs.Count(s => At(s.Data, i) == '-');
                weight[i] = gaps >= cutoff ? 0 : nref - gaps;
            }
        }
        else
        {
            output.Append("\nUsing core blocks defined in ").Append(referenceName).Append('\n');
        }

        int maxScore = 0;
        foreach (int w in weight)
        {
            if (w > 1)
                maxScore = (int)(maxScore + w * (w - 1) / 2.0);
        }

        if (maxScore <= 0)
            throw new ArgumentException("Error in reference alignment");

        // every residue of the test alignment is coded with the reference column (1-based) of the same residue, when that column counts
        var code = new int[nref][];
        for (int i = 0; i < nref; i++)
            code[i] = new int[maxlen];
        for (int s = 0; s < ntest; s++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            if (xref[s] < 0)
                continue;
            string r = seqs[xref[s]].Data;
            string t = testAln[s].Data;
            int j = 0, ix = 0;
            for (; j < refmax; j++)
            {
                if (At(r, j) != '-')
                {
                    ix = j + 1;
                    break;
                }
            }

            for (int i = 0; i < maxlen; i++)
            {
                if (At(t, i) == '-')
                    continue;
                if (ix > 0 && weight[ix - 1] > 0 && At(r, ix - 1) != '-')
                    code[xref[s]][i] = ix;
                for (j++; j < refmax; j++)
                {
                    if (At(r, j) != '-')
                    {
                        ix = j + 1;
                        break;
                    }
                }
            }
        }

        long sp = 0;
        int correct = 0, columns = 0;
        var columnResult = new int[maxlen];
        var groupSize = new int[nref];
        var groupCode = new int[nref];
        for (int i = 0; i < maxlen; i++)
        {
            int groups = 0;
            Array.Clear(groupSize);
            for (int j = 0; j < nref; j++)
            {
                int c = code[j][i];
                if (c == 0)
                    continue;
                int k = Array.IndexOf(groupCode, c, 0, groups);
                if (k < 0)
                {
                    groupCode[groups] = c;
                    groupSize[groups++] = 1;
                }
                else
                {
                    groupSize[k]++;
                }
            }

            for (int j = 0; j < nref; j++)
            {
                if (groupSize[j] > 1)
                    sp += (long)groupSize[j] * (groupSize[j] - 1) / 2;
            }

            if (code[0][i] > 0 && groupSize[0] >= weight[code[0][i] - 1])
                columnResult[i] = 1;
            if (code[0][i] != 0)
                columns++;
            correct += columnResult[i];
        }

        if (verbose)
            AppendVerbose(output, testAln, code[0], columnResult, maxlen);

        int tc = columns > 0 ? (int)(100f * correct / columns) : correct;
        float sumOfPairs = (float)sp / maxScore;
        double total = (float)tc / 100.0;
        output.Append("\n\tSP score= ").Append(CFormat.Fixed(sumOfPairs, 3)).Append('\n');
        output.Append("\n\tTC score= ").Append(CFormat.Fixed(total, 3)).Append('\n');
        output.Append("auto ").Append(testName).Append(' ').Append(CFormat.Fixed(sumOfPairs, 3)).Append(' ').Append(CFormat.Fixed(total, 3)).Append('\n');
        return new BaliScoreResult(sumOfPairs, total, coreMethod, output.ToString());
    }

    /// <summary>
    /// <c>bali_score ref_aln test_aln</c> of version 4.0 (rv100) and its forms <c>bali_score_reliable</c> and <c>bali_score_block</c>: the column score CS of the core blocks, which the XML reference gives as
    /// BLOCK features of the sequences (blocks of equal colour are one block; "LBLOCK" features are skipped). The test alignment is MSF or FASTA.
    /// </summary>
    /// <param name="reference">Text of the BAliBASE XML reference alignment.</param>
    /// <param name="test">Text of the alignment to score (MSF or FASTA).</param>
    /// <param name="referenceName">The reference file name the output names.</param>
    /// <param name="testName">The test file name the output names.</param>
    /// <param name="mode">The program: overall score, reliable sequences only, or one line per block.</param>
    /// <param name="cancellationToken">Cancels the computation.</param>
    /// <returns>The column score, the blocks and the standard output.</returns>
    /// <exception cref="ArgumentException">An input the program refuses; the message is the program's.</exception>
    public static BaliColumnScoreResult ColumnScore(string reference, string test, string referenceName = "ref_aln", string testName = "test_aln", BaliColumnScoreMode mode = BaliColumnScoreMode.Overall, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(test);
        ArgumentNullException.ThrowIfNull(referenceName);
        ArgumentNullException.ThrowIfNull(testName);
        if (!Enum.IsDefined(mode))
            throw new ArgumentOutOfRangeException(nameof(mode));
        var output = new StringBuilder();
        if (!Lines(reference).Any(l => l.StartsWith("<?xml", StringComparison.Ordinal)))
            throw new ArgumentException($"Bad format in reference aln file [{referenceName}]");
        if (mode == BaliColumnScoreMode.Reliable)
            output.Append("Using XML format reference alignment\n");
        var refAln = ReadXml(reference);
        var seqs = refAln.Sequences;
        int nref = seqs.Count;
        if (nref == 0)
            throw new ArgumentException($"Error: no sequences in {referenceName}");
        var testAln = ReadRv100(Lines(test));
        if (testAln.Count == 0)
        {
            string what = mode == BaliColumnScoreMode.Reliable ? testName : $"test alignment {testName}";
            throw new ArgumentException($"Error: no sequences in {what}");
        }
        if (testAln.Count != nref)
            throw new ArgumentException($"Error: {nref} sequences in {referenceName} and {testAln.Count} in {testName}");

        var xref = new int[nref];
        for (int i = 0; i < nref; i++)
        {
            xref[i] = testAln.FindIndex(s => string.Equals(s.Name, seqs[i].Name, StringComparison.OrdinalIgnoreCase));
            if (xref[i] < 0)
                throw new ArgumentException($"Error: sequence {seqs[i].Name} not found in test aln {testName}");
        }

        int refmax = seqs.Max(s => s.Data.Length);
        int maxlen = testAln.Max(s => s.Data.Length);
        output.Append("\nComparing test alignment in ").Append(testName).Append("\nwith reference alignment in ").Append(referenceName).Append(mode == BaliColumnScoreMode.Reliable ? "\n" : "\n\n");

        int nblocks = 0;
        foreach (var s in seqs)
        {
            foreach (var f in s.Features)
            {
                if (f.Type == BlockFeature && f.Note != "LBLOCK" && f.Color > nblocks)
                    nblocks = f.Color;
            }
        }

        if (nblocks >= 100_000)
            throw new ArgumentException("A BLOCK feature has an impossible fcolor.");
        nblocks++;
        var blocks = new Block[nblocks];
        for (int b = 0; b < nblocks; b++)
            blocks[b] = new Block();
        for (int i = 0; i < nref; i++)
        {
            if (mode == BaliColumnScoreMode.Reliable && seqs[i].Features.Any(f => f.Type == SequenceErrorFeature))
                continue;
            foreach (var f in seqs[i].Features)
            {
                if (f.Type != BlockFeature || f.Note == "LBLOCK" || f.Color < 0)
                    continue;
                var (startColumn, endColumn) = Columns(seqs[i].Data, f.Start, f.Stop);
                var block = blocks[f.Color];
                if (block.Members.Count == 0 || block.Start < startColumn)
                    block.Start = startColumn;
                if (block.Members.Count == 0 || block.End > endColumn)
                    block.End = endColumn;
                block.Length = f.Stop - f.Start + 1;
                block.Members.Add(i);
            }
        }

        // refColumn: the reference column of a residue, -1 for a gap; testColumnOf: the test column of the residue in that reference column (0 for a gap column, as the program's cleared array leaves it)
        var refColumn = new int[nref][];
        var testColumnOf = new int[nref][];
        for (int s = 0; s < nref; s++)
        {
            refColumn[s] = new int[refmax];
            testColumnOf[s] = new int[refmax];
            string t = testAln[xref[s]].Data;
            int j = 0;
            for (int i = 0; i < refmax; i++)
            {
                if (i >= seqs[s].Data.Length || seqs[s].Data[i] == '-')
                {
                    refColumn[s][i] = -1;
                    continue;
                }

                refColumn[s][i] = i;
                while (j < maxlen && j < t.Length && t[j] == '-')
                    j++;
                testColumnOf[s][i] = j;
                j++;
            }
        }

        float maxColumnScore = 0, columnScore = 0;
        var reported = new List<BaliScoreBlock>();
        for (int n = 0; n < nblocks; n++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            var block = blocks[n];
            if (block.Members.Count <= 1 || block.End <= block.Start)
                continue;
            int percent = (int)((float)block.Members.Count * 100.0 / (float)nref);
            var possible = new int[block.End - block.Start + 1];
            var found = new int[block.End - block.Start + 1];
            for (int i = 0; i < block.Members.Count; i++)
            {
                int a = block.Members[i];
                for (int j = i + 1; j < block.Members.Count; j++)
                {
                    int b = block.Members[j];
                    for (int k = block.Start; k <= block.End; k++)
                    {
                        int ra = At(refColumn[a], k), rb = At(refColumn[b], k);
                        if (ra >= 0 && ra == rb)
                            possible[k - block.Start]++;
                        int ta = At(testColumnOf[a], k), tb = At(testColumnOf[b], k);
                        if (ta >= 0 && ta == tb)
                            found[k - block.Start]++;
                    }
                }
            }

            float blockScore = 0, blockMax = 0;
            for (int k = 0; k < possible.Length; k++)
            {
                if (possible[k] > 0)
                {
                    blockMax += block.Members.Count;
                    if (found[k] == possible[k])
                        blockScore += block.Members.Count;
                }
            }

            float blockColumnScore = blockMax > 0 ? blockScore / blockMax : 0;
            maxColumnScore += blockMax;
            columnScore += blockScore;

            int disordered = 0;
            foreach (int s in block.Members)
            {
                foreach (var f in seqs[s].Features)
                {
                    if (f.Type != DisorderFeature)
                        continue;
                    var (startColumn, endColumn) = Columns(seqs[s].Data, f.Start, f.Stop);
                    int overlap = Math.Min(block.End, endColumn) - Math.Max(block.Start, startColumn) + 1;
                    if (overlap > 0)
                    {
                        disordered += overlap;
                        break;
                    }
                }
            }

            int area = block.Members.Count * block.Length;
            int percentDisorder = area != 0 ? (int)((float)disordered * 100.0 / (float)area) : 0;
            float distance = MeanDistance(seqs, block);
            string first = seqs[block.Members[0]].Name;
            reported.Add(new BaliScoreBlock(n, first, block.Start, block.End, block.Length, percent, distance, percentDisorder, blockColumnScore));
            if (mode == BaliColumnScoreMode.Blocks)
                output.Append(CultureInfo.InvariantCulture, $"BCS {n} {first} {block.Start} {block.End} {block.Length} {percent} {CFormat.Fixed(distance, 2)} {percentDisorder} {CFormat.Fixed(blockColumnScore, 2)}\n");
        }

        columnScore = maxColumnScore > 0 ? columnScore / maxColumnScore : 0;
        if (mode != BaliColumnScoreMode.Blocks)
            output.Append(mode == BaliColumnScoreMode.Reliable ? "\n\tCS score= " : "\tCS score= ").Append(CFormat.Fixed(columnScore, 3)).Append('\n');
        return new BaliColumnScoreResult(columnScore, reported, output.ToString());
    }

    // ------------------------------------------------------------------ helpers

    private const int BlockFeature = 1, DisorderFeature = 2, SequenceErrorFeature = 3, OtherFeature = 0;

    private sealed class Feature
    {
        public int Type;
        public int Start, Stop, Color;
        public string Note = string.Empty;
    }

    private sealed record Sequence(string Name, string Data, IReadOnlyList<Feature> Features);

    private sealed class ColumnScoreData
    {
        public string Name = string.Empty;
        public List<int> Data = [];
        public int Length;
    }

    private sealed class BaliAlignment(List<Sequence> sequences)
    {
        public List<Sequence> Sequences { get; } = sequences;

        public List<ColumnScoreData> ColumnScores { get; } = [];
    }

    private sealed class Block
    {
        public int Start, End, Length;
        public List<int> Members { get; } = [];
    }

    private static char At(string s, int i) => i >= 0 && i < s.Length ? s[i] : '-';

    private static int At(int[] a, int i) => i >= 0 && i < a.Length ? a[i] : 0;

    private static List<string> Lines(string text) => [.. MummerCText.Fgets(text, LineSize)];

    private static bool CSpace(char c) => c is ' ' or '\t' or '\n' or '\r' or '\v' or '\f';

    private static bool Blank(string line)
    {
        foreach (char c in line)
        {
            if (c == '\n' || c == '\0')
                break;
            if (!char.IsAsciiDigit(c) && !CSpace(c) && c is not ('*' or ':' or '.'))
                return false;
        }

        return true;
    }

    // countmsf / count_msf_seqs: the number of lines of the first block after "//"; 0 when no blank line ends it
    private static int CountMsf(IReadOnlyList<string> lines, int from = 0)
    {
        int i = AfterDivider(lines, from);
        while (i < lines.Count && Blank(lines[i]))
            i++;
        i++;       // the first line of the block

        int n = 1;
        while (i < lines.Count)
        {
            if (Blank(lines[i++]))
                return n;
            n++;
        }

        return 0;
    }

    // the index of the line after the first "//" line (the number of lines when there is none)
    private static int AfterDivider(IReadOnlyList<string> lines, int from)
    {
        for (int i = from; i < lines.Count; i++)
        {
            if (lines[i].StartsWith("//", StringComparison.Ordinal))
                return i + 1;
        }

        return lines.Count;
    }

    // one sequence of a PileUp file: the seqno-th line of every block (read_msf / get_msf_seq)
    private static (string Name, string Data) ReadMsfSequence(IReadOnlyList<string> lines, int seqno)
    {
        int i = AfterDivider(lines, 0);
        string name = string.Empty;
        var data = new StringBuilder();
        while (i < lines.Count)
        {
            string line = lines[i++];
            if (Blank(line))
                continue;
            for (int s = 0; s < seqno && i < lines.Count; s++)
                line = lines[i++];
            int j = 0;
            while (j < line.Length && line[j] == ' ')
                j++;
            int k = line.IndexOf(' ', j);
            if (k < 0)
                k = line.Length;
            name = line[j..k].TrimEnd('\n');
            for (int p = k; p < line.Length && line[p] != '\n' && line[p] != '\0'; p++)
            {
                char c = line[p] switch
                {
                    '.' or '~' => '-',
                    '*' => 'X',
                    char other => other,
                };
                if (char.IsAsciiLetter(c) || c == '-')
                    data.Append(c);
            }

            while (i < lines.Count && !Blank(lines[i]))
                i++;
            i++;       // the blank line that ends the block
        }

        return (name, data.ToString());
    }

    private static List<Sequence> ReadMsf301(IReadOnlyList<string> lines, int n)
    {
        var result = new List<Sequence>(n);
        for (int s = 0; s < n; s++)
        {
            var (name, data) = ReadMsfSequence(lines, s);
            result.Add(new Sequence(name, data, []));
        }

        return result;
    }

    private static string SequenceName(string name)
    {
        if (name.Length > NameLimit)
            name = name[..NameLimit];
        var chars = name.TrimEnd(' ', '\t', '\n', '\r', '\v', '\f').ToCharArray();
        for (int i = 0; i < chars.Length; i++)
        {
            if (chars[i] is ' ' or ';' or ',' or '(' or ')' or ':')
                chars[i] = '_';
        }

        return new string(chars);
    }

    // readseqs of version 4.0: PileUp / MSF or FASTA; residues become lower case, everything else '-'
    private static List<Sequence> ReadRv100(List<string> lines)
    {
        var result = new List<Sequence>();
        int first = 0;
        while (first < lines.Count && Blank(lines[first]))
            first++;
        if (first == lines.Count)
            return result;
        string head = lines[first];
        int end = head.Length;
        while (end > 0 && (head[end - 1] <= ' ' || head[end - 1] > '~'))
            end--;
        var chars = head[..end].ToCharArray();
        for (int i = 0; i < Math.Min(7, chars.Length); i++)
            chars[i] = char.ToUpperInvariant(chars[i]);
        head = new string(chars);

        static string Lower(string data) => new([.. data.Select(c => char.IsAsciiLetter(c) ? char.ToLowerInvariant(c) : '-')]);

        if (head.StartsWith("PILEUP", StringComparison.Ordinal) || (head.Contains("MSF", StringComparison.Ordinal) && head.EndsWith("..", StringComparison.Ordinal)))
        {
            int n = first + 1 < lines.Count ? CountMsf(lines, first + 2) : 0;
            for (int s = 0; s < n; s++)
            {
                var (name, data) = ReadMsfSequence(lines, s);
                result.Add(new Sequence(SequenceName(name), Lower(data), []));
            }

            return result;
        }

        if (!head.StartsWith('>'))
            return result;
        int count = 1 + lines.Skip(first + 1).Count(l => l.StartsWith('>'));
        int at = 0;
        for (int s = 0; s < count; s++)
        {
            while (at < lines.Count && !lines[at].StartsWith('>'))
                at++;
            if (at == lines.Count)
                break;
            string line = lines[at++];
            int i = 1;
            while (i < line.Length && line[i] == ' ')
                i++;
            string name = i < line.Length ? line[i..] : string.Empty;
            if (name.Length > NameLimit)
                name = name[..NameLimit];
            int space = name.Length > 1 ? name.IndexOf(' ', 1) : -1;
            if (space >= 0)
                name = name[..space];
            if (at == lines.Count)
                break;
            var data = new StringBuilder();
            while (at < lines.Count)
            {
                string body = lines[at];
                bool header = false;
                foreach (char c in body)
                {
                    if (c is '\n' or '\0')
                        break;
                    if (c == '>')
                    {
                        header = true;
                        break;
                    }

                    if (char.IsAsciiLetter(c) || c == '-')
                        data.Append(c);
                }

                if (header)
                    break;
                at++;
            }

            result.Add(new Sequence(SequenceName(name), Lower(data.ToString()), []));
        }

        return result;
    }

    // pos2col: the columns of the residues number start and stop (0-based) of an aligned sequence
    private static (int Start, int End) Columns(string data, int start, int stop)
    {
        if (start < 0)
            return (-1, -1);
        int residues = 0, i;
        for (i = 0; i < data.Length; i++)
        {
            if (char.IsAsciiLetter(data[i]))
                residues++;
            if (residues == start + 1)
                break;
        }

        int first = i;
        if (stop <= start)
            return (first, first);
        for (i++; i < data.Length; i++)
        {
            if (char.IsAsciiLetter(data[i]))
                residues++;
            if (residues == stop + 1)
                break;
        }

        return (first, i);
    }

    // md_score: the mean over the columns of exp(-d / 2), d = mean distance of the residue pairs of the column; the distance of two residues is the Euclidean distance of their Gonnet PAM250 columns
    private static float MeanDistance(IReadOnlyList<Sequence> seqs, Block block)
    {
        var gonnet = SubstitutionMatrix.Get("GONNET1992");
        var matrix = new float[26, 26];
        for (int a = 0; a < 26; a++)
        {
            for (int b = 0; b < 26; b++)
            {
                if (gonnet.TryGetValue((char)('A' + a), (char)('A' + b), out decimal v))
                    matrix[a, b] = (int)(v * 10) * 0.1f;
            }
        }

        var distance = new float[26, 26];
        for (int i = 0; i < 26; i++)
        {
            for (int j = i + 1; j < 26; j++)
            {
                float sum = 0;
                for (int r = 0; r < 26; r++)
                {
                    float diff = matrix[r, j] - matrix[r, i];
                    sum += diff * diff;
                }

                distance[i, j] = distance[j, i] = (float)Math.Sqrt(sum);
            }
        }

        float total = 0;
        int members = block.Members.Count;
        var frequency = new float[26, 26];
        for (int p = block.Start; p <= block.End; p++)
        {
            Array.Clear(frequency);
            for (int i = 0; i < members; i++)
            {
                char c = At(seqs[block.Members[i]].Data, p);
                if (!char.IsAsciiLetter(c))
                    continue;
                for (int j = i + 1; j < members; j++)
                {
                    char d = At(seqs[block.Members[j]].Data, p);
                    if (char.IsAsciiLetter(d))
                        frequency[char.ToUpperInvariant(c) - 'A', char.ToUpperInvariant(d) - 'A']++;
                }
            }

            float mean = 0;
            for (int i = 0; i < 26; i++)
            {
                for (int j = 0; j < 26; j++)
                    mean += distance[i, j] * frequency[i, j];
            }

            mean = (float)(mean / ((float)members * (float)(members - 1) / 2.0));
            total += (float)Math.Exp((double)-mean / 2.0);
        }

        return total / (block.End - block.Start + 1);
    }

    private static void AppendVerbose(StringBuilder output, IReadOnlyList<Sequence> test, int[] firstCode, int[] columnResult, int length)
    {
        const int Width = 50;
        output.Append("\n\n");
        for (int k = 0; k <= length / Width; k++)
        {
            foreach (var s in test)
            {
                output.Append(s.Name.PadLeft(20)).Append("   ");
                for (int j = 0; j < Width && k * Width + j < length; j++)
                    output.Append(At(s.Data, k * Width + j));
                output.Append('\n');
            }

            output.Append('\n').Append("\n                       ");
            for (int j = 0; j < Width && k * Width + j < length; j++)
                output.Append(firstCode[k * Width + j] != 0 ? (char)('0' + columnResult[k * Width + j]) : '.');
            output.Append("\n\n");
        }
    }

    // ------------------------------------------------------------------ XML

    // The element handling of the programs: an element is processed when it ends or when its first child starts, with the character data collected since the last processed element; newlines are dropped
    // (the parser delivers every newline on its own and the handler removes it).
    private static BaliAlignment ReadXml(string text)
    {
        var sequences = new List<Sequence>();
        var alignment = new BaliAlignment(sequences);
        var features = new List<Feature>();
        var counts = new Dictionary<int, List<Feature>>();
        int featureType = OtherFeature;
        Feature? current = null;
        int columnScore = -1;
        string name = string.Empty;
        string? element = null;
        StringBuilder? content = null;

        void Process()
        {
            string value = content?.ToString() ?? string.Empty;
            switch (element)
            {
                case "sequence":
                    features = [];
                    counts.Clear();
                    current = null;
                    columnScore = -1;
                    name = string.Empty;
                    break;
                case "seq-name":
                    name = value;
                    break;
                case "ftype":
                    int? type = value switch
                    {
                        "BLOCK" => BlockFeature,
                        "DISORDER" => DisorderFeature,
                        "SEQERR" => SequenceErrorFeature,
                        "DOMAIN" or "PFAM-A" or "PFAM-B" or "PROSITE" or "ELM" or "SITE" or "TRANSMEM" or "REPEAT" or "COIL" or "SIGNAL" or "STRUCT" or "VARSPLIC" or "VARIANT" or "ANCHOR" or "REGION" or "PHYLOBLOCK" or "MOD_RES" or "LOWCOMP" or "UNKNOWN" => OtherFeature,
                        _ => null,       // an unknown name keeps the type of the previous feature
                    };
                    featureType = type ?? featureType;
                    current = new Feature { Type = featureType };
                    features.Add(current);
                    break;
                case "fstart":
                    if (current is not null)
                        current.Start = AtoI(value) - 1;
                    break;
                case "fstop":
                    if (current is not null)
                        current.Stop = AtoI(value) - 1;
                    break;
                case "fcolor":
                    if (current is not null)
                        current.Color = AtoI(value);
                    break;
                case "fnote":
                    if (current is not null)
                        current.Note = value.TrimStart(' ', '\t', '\r', '\v', '\f');
                    break;
                case "column-score":
                    if (columnScore < 100)
                        columnScore++;
                    break;
                case "colsco-name":
                    if (columnScore is >= 0 and < 100 && content is not null)
                        ScoreAtIndex(alignment.ColumnScores, columnScore).Name = value;
                    break;
                case "colsco-data":
                    if (columnScore is >= 0 and < 100 && content is not null)
                    {
                        var data = ScoreAtIndex(alignment.ColumnScores, columnScore);
                        data.Length = value.Count(CSpace);
                        data.Data = [.. value.Split([' ', '\t', '\n'], StringSplitOptions.RemoveEmptyEntries).Take(data.Length + 11).Select(AtoI)];
                    }

                    break;
                case "seq-data":
                    var residues = new StringBuilder(value.Length);
                    foreach (char c in value)
                    {
                        if (!CSpace(c))
                            residues.Append(c);
                    }

                    sequences.Add(new Sequence(name, residues.ToString(), features));
                    break;
            }
        }

        void Flush()
        {
            if (element is null)
                return;
            Process();
            element = null;
            content = null;
        }

        var settings = new XmlReaderSettings { DtdProcessing = DtdProcessing.Ignore, XmlResolver = null, IgnoreWhitespace = false, CheckCharacters = false };
        try
        {
            using var reader = XmlReader.Create(new StringReader(text), settings);
            while (reader.Read())
            {
                switch (reader.NodeType)
                {
                    case XmlNodeType.Element:
                        Flush();
                        element = reader.Name;
                        if (reader.IsEmptyElement)
                            Flush();
                        break;
                    case XmlNodeType.EndElement:
                        Flush();
                        break;
                    case XmlNodeType.Text or XmlNodeType.CDATA or XmlNodeType.Whitespace or XmlNodeType.SignificantWhitespace when reader.Depth > 0:
                        content ??= new StringBuilder();
                        foreach (char c in reader.Value)
                        {
                            if (c is not ('\n' or '\r'))
                                content.Append(c);
                        }

                        break;
                }
            }
        }
        catch (XmlException e)
        {
            throw new ArgumentException($"Parse error at line {e.LineNumber.ToString(CultureInfo.InvariantCulture)}: {e.Message}", e);
        }

        return alignment;
    }

    private static ColumnScoreData ScoreAtIndex(List<ColumnScoreData> list, int index)
    {
        while (list.Count <= index)
            list.Add(new ColumnScoreData());
        return list[index];
    }

    // C atoi: optional white space and sign, then digits; anything else ends the number
    private static int AtoI(string s)
    {
        int i = 0;
        while (i < s.Length && CSpace(s[i]))
            i++;
        int sign = 1;
        if (i < s.Length && s[i] is '+' or '-')
            sign = s[i++] == '-' ? -1 : 1;
        long value = 0;
        while (i < s.Length && char.IsAsciiDigit(s[i]) && value < int.MaxValue)
            value = value * 10 + (s[i++] - '0');
        return (int)Math.Clamp(sign * value, int.MinValue, int.MaxValue);
    }
}
