// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S138, S1143, S2234
using System.Globalization;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.PairwiseAlignment;

using Seqeron.Genomics.Analysis;

public static partial class EmbossPairwisePrograms
{
    private static readonly string[] PrettyColourNames =
        ["BLACK", "RED", "YELLOW", "GREEN", "AQUAMARINE", "PINK", "WHEAT", "GREY", "BROWN", "BLUE", "BLUEVIOLET", "CYAN", "TURQUOISE", "MAGENTA", "SALMON", "WHITE"];

    private const int PBlack = 0, PRed = 1, PYellow = 2, PGreen = 3, PWheat = 6, PGrey = 7, PBrown = 8, PBlue = 9, PBlueviolet = 10, PCyan = 11, PWhite = 15;
    private const int BoxTop = 1, BoxBot = 2, BoxLef = 4, BoxRig = 8, BoxColoured = 0x10;

    // ajGraphicsCheckColourS: the colour of a name (the case is ignored), -1 for a name the library does not know
    private static int PrettyCheckColour(string name)
    {
        for (int i = 0; i < PrettyColourNames.Length; i++)
        {
            if (string.Equals(name, PrettyColourNames[i], StringComparison.OrdinalIgnoreCase))
                return i;
        }

        return -1;
    }

    // ajGraphicsBasecolourNewProt / ajGraphicsBasecolourNewNuc: the colour of every matrix code (position 1 ...) by its letter; the array of the library holds 28 colours
    private static int[] PrettyBaseColours(string codes, bool protein)
    {
        const string alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";
        int[] prot =
        [
            PBlack, PBlack, PYellow, PRed, PRed, PWheat, PGrey, PBlue, PBlack, PBlack, PBlue, PBlack, PYellow, PGreen, PBlack, PBlueviolet, PGreen, PBlue, PCyan, PCyan, PBlack, PBlack, PWheat, PBlack, PWheat, PBlack, PBlack, PBlack,
        ];
        int[] nuc =
        [
            PGreen, PYellow, PBlue, PYellow, PYellow, PYellow, PBlack, PYellow, PYellow, PYellow, PYellow, PYellow, PYellow, PYellow, PYellow, PYellow, PYellow, PYellow, PYellow, PRed, PRed, PYellow, PYellow, PYellow, PYellow, PYellow, PYellow,
        ];
        var colours = protein ? prot : nuc;
        if (codes.Length + 1 > 28)
            throw new InvalidOperationException("The matrix has more than 27 codes: the colour table of the library (28 entries) is written past its end (valgrind: invalid write).");
        var ret = new int[28];
        for (int i = 0; i < codes.Length; i++)
        {
            int j = alphabet.IndexOf(codes[i], StringComparison.Ordinal);
            if (j >= 0)
                ret[i + 1] = colours[j];
        }

        return ret;
    }

    /// <summary>
    /// <c>prettyplot</c> of EMBOSS 6.6.0 (<c>emboss/prettyplot.c</c>; B09 WP111, F440, R15-11): an alignment drawn with a consensus, boxes and colours: the residues of the columns are scored against each other with the matrix (the sum of the
    /// matrix scores times the weights, per row), the consensus of a column is the residue with the largest matching weight when it reaches <c>-ratio</c> times the weight of the set (<c>-plurality</c>), with the four collision checks of
    /// <c>-alternative</c>; the residues are drawn by their colour (identical / similar / other, by residue class or by shade) with the boxes round the residues that match the consensus, page by page (<c>ajGraphNewpage</c>).
    /// The graph of <c>-graph</c> is the file of the data device or the null devices; the devices that draw with plplot are refused (R15-12).
    /// </summary>
    internal static EmbossRunResult Prettyplot(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("prettyplot");
        ctx.InputType ??= "gapany";
        EmbossSeqset? set;
        IEmbossScoring matrix;
        int numres, blocksperline, identity, charlen, alternative;
        bool colourbyconsensus, colourbyresidues, boxit, boxcol, shownames, shownumbers, listoptions, consensus, collision, portrait;
        string shade, sidentity, ssimilarity, sother, sboxcolval;
        float ratio;
        EmbossGraphDraw? graph;
        try
        {
            // aligned: Y -> ajSeqsetFill in the ACD
            set = EmbossSeqset.Read("prettyplot", a.Raw("sequences") ?? "", files, a.Sequence("sequences"), ctx, "gapany", aligned: true);
            if (set is null)
                return EmbossProgramBase.Died(ctx, "sequences");
            bool protein = set.Seqs[0].Type == "P" || (!set.IsNuc && EmbossSeqType.IsProt(set.Seqs[0].Type, set.Seqs[0].SeqText));
            string matrixName = a.Raw("matrixfile") ?? (protein ? "EBLOSUM62" : "EDNAFULL");
            if (matrixName.Length == 0)
            {
                ctx.Error("Matrix is required");
                throw a.Die("matrixfile");
            }

            var read = ReadMatrix(matrixName, files, ctx, real: false, out var fatal);
            if (fatal is not null)
                return fatal;
            if (read is null)
            {
                ctx.Error($"Unable to read matrix '{matrixName}'");
                throw a.Die("matrixfile");
            }

            matrix = read;
            numres = a.Int("residuesperline", 50);
            blocksperline = a.IntClamped("blocksperline", 1, 1, numres, ctx);
            colourbyconsensus = a.Bool("ccolours", true);
            sidentity = a.String("cidentity", "RED");
            ssimilarity = a.String("csimilarity", "GREEN");
            sother = a.String("cother", "BLACK");
            colourbyresidues = a.Bool("docolour", false);
            shade = a.StringChecked("shade", "", 0, 4, "^([BPLW]{4})?$");
            a.FloatArray("pair", "1.5,1.0,0.5", 3, 0.0f, 3, ctx);
            identity = a.IntClamped("identity", 0, 0, int.MaxValue, ctx);
            boxit = a.Bool("doboxes", true);
            boxcol = a.Bool("boxcol", false);
            sboxcolval = a.String("boxuse", "GREY");
            shownames = a.Bool("name", true);
            charlen = a.Int("maxnamelen", 10);
            shownumbers = a.Bool("number", true);
            listoptions = a.Bool("listoptions", true);
            ratio = a.FloatClamped("ratio", 0.5f, 0.0f, 1.0f, ctx);
            consensus = a.Bool("consensus", false);
            collision = a.Bool("collision", true);
            alternative = int.Parse(a.List("alternative", "0", AlternativeValues, 1, 1)[0], CultureInfo.InvariantCulture);
            a.Int("showscore", -1);
            portrait = a.Bool("portrait", false);
            graph = EmbossGraphArgs.OpenDraw(a, ctx, "prettyplot", "graph", "Pretty plot", null, null, null, files);
            if (graph is null)
                return EmbossProgramBase.Died(ctx, "graph");
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        DateTime date = EmbossRunEnvironment.Current.RunDate ?? DateTime.Now;
        if (blocksperline == 0)
            throw new InvalidOperationException("prettyplot divides by -blocksperline (0 when -residuesperline is 0): the program stops with SIGFPE.");
        int resbreak = unchecked((numres + blocksperline - 1) / blocksperline);

        // ajSeqsetFill: the ACD did it (aligned: Y); ajSeqsetTrim
        var seqs = set.Seqs;
        int numseq = seqs.Count;
        uint setLen = unchecked((uint)set.Length);
        // the range of the set (ajSeqsetRead: the range of the USA or of -sbegin / -send, or the replies of -sask; ajSeqsetReverse mirrors it with its own rule: a zero end is not mirrored)
        int setBegin = seqs[0].Reversed ? -seqs[0].End : seqs[0].Begin, setEnd = seqs[0].Reversed ? -seqs[0].Begin : seqs[0].End;
        var (askedBegin, askedEnd) = a.SetRangeReplied("sequences");
        (setBegin, setEnd) = (askedBegin != 0 ? askedBegin : setBegin, askedEnd != 0 ? askedEnd : setEnd);
        if (seqs[0].Reversed)
            (setBegin, setEnd) = (setEnd != 0 ? -setEnd : setBegin, setBegin != 0 ? -setBegin : setEnd);

        foreach (var s in seqs)
            EmbossSeqRange.Trim(s);
        {
            int jbegin = setBegin > 0 ? setBegin - 1 : setBegin;
            int jend = setEnd > 0 ? setEnd - 1 : setEnd;
            int begin = 1 + EmbossInputSequence.PositionStart(unchecked((int)setLen), 0, jbegin);
            int end = 1 + EmbossInputSequence.PositionStart(unchecked((int)setLen), begin - 1, jend);
            bool early = false;
            if (setEnd != 0)
            {
                if (end < begin)
                    early = true;
                else
                    setLen = unchecked((uint)end);
            }

            if (!early && setBegin != 0)
                setLen = unchecked(setLen - (uint)begin);
        }

        graph.AppendTitle(a.Raw("sequences") ?? "");

        if (setLen > (1u << 24))
            throw new InvalidOperationException("The length of the set is below zero as an unsigned number: the allocation of the arrays of prettyplot depends on the memory of the machine.");
        int len = (int)setLen;
        var seqboxptr = boxit ? new int[numseq][] : null;
        if (seqboxptr is not null)
        {
            for (int i = 0; i < numseq; i++)
                seqboxptr[i] = new int[len];
        }

        int iboxcolval = 0;
        if (boxcol)
        {
            iboxcolval = PrettyCheckColour(sboxcolval);
            if (iboxcolval == -1)
                iboxcolval = PGrey;
        }

        var constr = new System.Text.StringBuilder();
        float fplural;
        {
            float totweight = 0.0f;
            foreach (var s in seqs)
                totweight += s.Weight;
            fplural = ratio * totweight;
        }

        // the matrix as the library holds it (ajMatrixGetMatrix, ajMatrixGetCvt, ajMatrixGetSize): the code of a residue by the conversion table, 0 for a character the matrix does not know; matsize = the labels + 1; a row the matrix does not have
        // is read past the array (InvalidOperationException from the reading of mat)
        int matsize = matrix.Size;
        var mat = new PrettyMatrix(matrix);
        var cvt = new int[128];
        for (int i = 0; i < 128; i++)
            cvt[i] = matrix.CodeK((char)i);

        var identical = new float[matsize];
        var matching = new float[matsize];
        var colcheck = new float[matsize];

        int numgaps = numres / resbreak;
        numgaps--;
        float ystart = 75.0f;
        if (portrait)
            graph.SetPortrait(true);

        int cidentity = PRed, csimilarity = PGreen, cother = PBlack;
        int[]? shadecolour = null;
        bool colourbyshade = false;
        if (shade.Length > 0)
        {
            shadecolour = new int[4];
            for (int i = 0; i < 4; i++)
            {
                char c = shade[i];
                shadecolour[i] = c is 'B' or 'b' ? PBlack : c is 'L' or 'l' ? PBrown : c is 'P' or 'p' ? PWheat : c is 'W' or 'w' ? PWhite : 0;
            }

            colourbyconsensus = colourbyresidues = false;
            colourbyshade = true;
        }

        if (colourbyconsensus && colourbyresidues)
            colourbyconsensus = false;

        int[]? colmat = null;
        if (colourbyconsensus)
        {
            cidentity = PrettyCheckColour(sidentity);
            if (cidentity == -1)
                cidentity = PRed;
            csimilarity = PrettyCheckColour(ssimilarity);
            if (csimilarity == -1)
                csimilarity = PGreen;
            cother = PrettyCheckColour(sother);
            if (cother == -1)
                cother = PBlack;
        }
        else if (colourbyresidues)
        {
            // ajSeqsetIsProt
            bool protein = set.Seqs[0].Type == "P" || (!set.IsNuc && EmbossSeqType.IsProt(set.Seqs[0].Type, set.Seqs[0].SeqText));
            colmat = PrettyBaseColours(matrix.Codes, protein);
        }

        string options = "";
        if (listoptions)
        {
            options = "-plurality " + CFormat.Fixed(fplural, 1);
            options += collision ? " -collision" : " -nocollision";
            options += boxit ? " -box" : " -nobox";
            options += boxcol ? " -boxcol" : " -noboxcol";
            if (colourbyconsensus)
                options += " -colbyconsensus";
            else if (colourbyresidues)
                options += " -colbyresidues";
            else if (colourbyshade)
                options += " -colbyshade";
            else
                options += " -nocolour";
            if (alternative == 2)
                options += " -alt 2";
            else if (alternative == 1)
                options += " -alt 1";
            else if (alternative == 3)
                options += " -alt 3";
        }

        var seqcolptr = new int[numseq][];
        for (int i = 0; i < numseq; i++)
            seqcolptr[i] = new int[len];
        var seqcharptr = new string[numseq];
        var seqnames = new string[numseq];
        var score = new float[numseq];
        var previous = new int[numseq];
        var seqcount = new int[numseq];
        var weights = new float[numseq];
        for (int i = 0; i < numseq; i++)
        {
            string text = seqs[i].SeqText;
            foreach (char c in text)
            {
                if (c > 127)
                    throw new InvalidOperationException("A residue above 127: the conversion table of the library is read at a negative index (valgrind: invalid read).");
            }

            // ajSeqsetFmtUpper
            seqcharptr[i] = text.ToUpperInvariant();
            if (seqcharptr[i].Length < len)
                throw new InvalidOperationException("The length of the set is longer than a sequence of it: the program reads past the end of the sequence (valgrind: invalid read).");
            seqnames[i] = seqs[i].Name;
            if (charlen >= 0 && charlen < seqnames[i].Length)
                seqnames[i] = seqnames[i][..charlen];
            weights[i] = seqs[i].Weight;
        }

        int Cv(string s, int k) => cvt[s[k]];

        // the size of a character: the data device keeps the default height and the scale in the library
        var (defheight, currentscale) = graph.GetCharsize();
        float xmin = -charlen - 2.0f;
        float xmax = (float)numres + 11.0f + (float)(numres / resbreak);
        float xmid = (xmax + xmin) / 2.0f;
        graph.OpenWin(xmin, xmax, 0.0f, ystart + 1.0f, ctx, date);
        var (ixlen, iylen) = graph.GetParamsPage();
        if (portrait)
            (ixlen, iylen) = (iylen, ixlen);
        (defheight, currentscale) = graph.GetCharsize();
        graph.SetCharscale(((float)ixlen / ((float)(numres + charlen + 1) * (currentscale * 1.5f))) / currentscale);
        (defheight, currentscale) = graph.GetCharsize();
        float yincr = (currentscale + 3.0f) * 0.3f;
        float y = ystart - 7.0f;
        if (options.Length > 0)
        {
            float fold = graph.SetCharscale(1.0f);
            graph.TextAtmid(xmid, 2.0, options);
            graph.SetCharscale(fold);
        }

        float consensusRows = (consensus ? 1.0f : 0.0f) * 2.0f;
        int seqperpage = CalcSeqPerPage(yincr, y, consensus);
        if (seqperpage > numseq)
            seqperpage = numseq;
        int count = 0;
        int oldfg = 0;
        if (boxit && boxcol)
            oldfg = graph.SetFgcolour(iboxcolval);

        var state = new PrettyState(graph, seqcharptr, seqcolptr, seqboxptr, seqcount, seqnames, numgaps, charlen, shownames, shownumbers, constr, cvt);

        int kmax = unchecked((int)(setLen - 1));
        int k;
        int gapcount = 0, countforgap = 0;
        int newILend = 0, newILstart;
        int startseq, endseq;
        int highindex = 0, identicalmaxindex, matchingmaxindex, boxindex;
        int currentstate = 0;
        float part;
        for (k = 0; k <= kmax; k++)
        {
            for (int i = 0; i < numseq; i++)
                score[i] = 0.0f;
            for (int i = 0; i < matsize; i++)
            {
                identical[i] = 0.0f;
                matching[i] = 0.0f;
                colcheck[i] = 0.0f;
            }

            for (int i = 0; i < numseq; i++)
            {
                int m1 = Cv(seqcharptr[i], k);
                for (int j = 0; j < numseq; j++)
                {
                    int m2 = Cv(seqcharptr[j], k);
                    if (m1 != 0 && m2 != 0)
                        score[i] += mat[m1, m2] * weights[j];
                }

                if (m1 != 0)
                    identical[m1] += weights[i];
            }

            highindex = -1;
            float scoremax = int.MinValue;
            for (int i = 0; i < numseq; i++)
            {
                if (score[i] > scoremax)
                {
                    scoremax = score[i];
                    highindex = i;
                }
            }

            for (int i = 0; i < numseq; i++)
            {
                int m1 = Cv(seqcharptr[i], k);
                if (matching[m1] == 0.0f)
                {
                    for (int j = 0; j < numseq; j++)
                    {
                        int m2 = Cv(seqcharptr[j], k);
                        if (m1 != 0 && m2 != 0 && mat[m1, m2] > 0)
                            matching[m1] += weights[j];
                    }
                }
            }

            matchingmaxindex = 0;
            identicalmaxindex = 0;
            for (int i = 0; i < numseq; i++)
            {
                int m1 = Cv(seqcharptr[i], k);
                if (identical[m1] > identical[identicalmaxindex])
                    identicalmaxindex = m1;
            }

            for (int i = 0; i < numseq; i++)
            {
                int m1 = Cv(seqcharptr[i], k);
                if (matching[m1] > matching[matchingmaxindex])
                    matchingmaxindex = m1;
                else if (matching[m1] == matching[matchingmaxindex])
                {
                    if (identical[m1] > identical[matchingmaxindex])
                        matchingmaxindex = m1;
                }
            }

            bool iscons = false;
            boxindex = -1;
            float max = -3.0f;
            if (highindex != -1 && matching[Cv(seqcharptr[highindex], k)] >= fplural)
            {
                iscons = true;
                boxindex = highindex;
            }
            else
            {
                for (int i = 0; i < numseq; i++)
                {
                    int m1 = Cv(seqcharptr[i], k);
                    if (matching[m1] > max)
                    {
                        max = matching[m1];
                        highindex = i;
                    }
                    else if (matching[m1] == max)
                    {
                        if (identical[m1] > identical[Cv(seqcharptr[highindex], k)])
                        {
                            max = matching[m1];
                            highindex = i;
                        }
                    }
                }

                if (matching[Cv(seqcharptr[highindex], k)] >= fplural)
                {
                    iscons = true;
                    boxindex = highindex;
                }
            }

            if (iscons)
            {
                if (!collision)
                {
                    if (alternative == 1)
                    {
                        for (int i = 0; i < numseq; i++)
                        {
                            int m1 = Cv(seqcharptr[i], k);
                            if (identical[m1] >= identical[identicalmaxindex] && m1 != identicalmaxindex)
                                iscons = false;
                        }
                    }
                    else if (alternative == 2)
                    {
                        for (int i = 0; i < numseq; i++)
                        {
                            int m1 = Cv(seqcharptr[i], k);
                            if ((matching[m1] >= matching[matchingmaxindex] && m1 != matchingmaxindex && mat[m1, matchingmaxindex] < 0.1)
                                || (identical[m1] >= identical[matchingmaxindex] && m1 != matchingmaxindex))
                                iscons = false;
                        }
                    }
                    else if (alternative == 3)
                    {
                        int ms = Cv(seqcharptr[highindex], k);
                        for (int i = 0; i < numseq; i++)
                        {
                            int m1 = Cv(seqcharptr[i], k);
                            if (ms != m1 && colcheck[m1] == 0.0f)
                            {
                                for (int j = 0; j < numseq; j++)
                                {
                                    int m2 = Cv(seqcharptr[j], k);
                                    if (mat[ms, m2] < 0.1)
                                    {
                                        if (mat[m1, m2] > 0.1)
                                            colcheck[m1] += weights[j];
                                    }
                                }
                            }
                        }

                        for (int i = 0; i < numseq; i++)
                        {
                            int m1 = Cv(seqcharptr[i], k);
                            if (colcheck[m1] >= fplural)
                                iscons = false;
                        }
                    }
                    else
                    {
                        for (int i = 0; i < numseq; i++)
                        {
                            int m1 = Cv(seqcharptr[i], k);
                            if (matching[m1] >= matching[matchingmaxindex] && m1 != matchingmaxindex && mat[m1, matchingmaxindex] < 0.1)
                                iscons = false;
                            if (identical[m1] >= identical[matchingmaxindex] && m1 != matchingmaxindex && mat[m1, matchingmaxindex] > 0.1)
                                iscons = false;
                        }

                        if (!iscons)
                        {
                            if (identical[identicalmaxindex] >= fplural)
                            {
                                iscons = true;
                                int jj = numseq;                     // the j of the program: the end of its last loop
                                for (int i = 0; i < numseq; i++)
                                {
                                    int m1 = Cv(seqcharptr[i], k);
                                    if (identical[m1] >= identical[identicalmaxindex] && m1 != identicalmaxindex)
                                        iscons = false;
                                    else if (matching[m1] >= matching[identicalmaxindex] && mat[m1, matchingmaxindex] <= 0.0)
                                        iscons = false;
                                    else if (m1 == identicalmaxindex)
                                        jj = i;
                                }

                                if (iscons)
                                {
                                    if (jj >= numseq)
                                        throw new InvalidOperationException("No row holds the residue with most identities: the program reads the sequence after the last one (valgrind: invalid read).");
                                    highindex = jj;
                                }
                            }
                        }
                    }
                }

                if (identity != 0)
                {
                    int jj = 0;
                    for (int i = 0; i < numseq; i++)
                    {
                        if (seqcharptr[highindex][k] == seqcharptr[i][k])
                            jj++;
                    }

                    if (jj < identity)
                        iscons = false;
                }
            }

            // a full line of residues: the boxes have been defined up to here
            if (count >= numres)
            {
                float rowsHeight = yincr * ((float)numseq + 2.0f + consensusRows);
                y = y - rowsHeight;
                if (y < yincr * ((float)numseq + 2.0f + consensusRows))
                {
                    y = ystart - 6.0f;
                    startseq = 0;
                    endseq = seqperpage;
                    newILstart = newILend;
                    newILend = k;
                    while (startseq < numseq)
                    {
                        if (endseq > numseq)
                            endseq = numseq;
                        PrettyFillInBoxes(state, numseq, len, startseq, endseq, newILstart, newILend, numres, resbreak, boxit, boxcol, consensus, ystart, yincr);
                        startseq = endseq;
                        endseq += seqperpage;
                        graph.NewPage();
                    }
                }

                count = 0;
                gapcount = 0;
            }

            count++;
            countforgap++;

            for (int j = 0; j < numseq; j++)
            {
                if (boxit)
                {
                    seqboxptr![j][k] = 0;
                    if (boxindex != -1)
                    {
                        int myindex = boxindex;
                        if (mat[Cv(seqcharptr[j], k), Cv(seqcharptr[myindex], k)] > 0)
                            part = 1.0f;
                        else if (identical[Cv(seqcharptr[j], k)] >= fplural)
                            part = 1.0f;
                        else
                            part = 0.0f;
                        if (previous[j] != part)
                            seqboxptr[j][k] |= BoxLef;
                        if (j == 0)
                        {
                            if (part != 0.0f)
                            {
                                currentstate = 1;
                                seqboxptr[j][k] |= BoxTop;
                            }
                            else
                                currentstate = 0;
                        }
                        else if (part != currentstate)
                        {
                            seqboxptr[j][k] |= BoxTop;
                            currentstate = (int)part;
                        }

                        if (j == numseq - 1 && currentstate != 0)
                            seqboxptr[j][k] |= BoxBot;
                        previous[j] = (int)part;
                    }
                    else
                    {
                        part = 0;
                        if (previous[j] != 0)
                            seqboxptr[j][k] |= BoxLef;
                        previous[j] = 0;
                    }

                    if (count == numres || k == kmax || countforgap >= resbreak)
                    {
                        if (previous[j] != 0)
                            seqboxptr[j][k] |= BoxRig;
                        previous[j] = 0;
                    }
                }

                if (boxit && boxcol && boxindex != -1)
                {
                    int myindex = boxindex;
                    if (mat[Cv(seqcharptr[j], k), Cv(seqcharptr[myindex], k)] > 0 || identical[Cv(seqcharptr[j], k)] >= fplural)
                        seqboxptr![j][k] |= BoxColoured;
                }

                if (colourbyconsensus)
                {
                    part = mat[Cv(seqcharptr[j], k), Cv(seqcharptr[highindex], k)];
                    if (iscons && seqcharptr[highindex][k] == seqcharptr[j][k])
                        seqcolptr[j][k] = cidentity;
                    else if (part > 0.0)
                        seqcolptr[j][k] = csimilarity;
                    else
                        seqcolptr[j][k] = cother;
                }
                else if (colourbyresidues)
                    seqcolptr[j][k] = colmat![Cv(seqcharptr[j], k)];
                else if (iscons && colourbyshade)
                {
                    part = mat[Cv(seqcharptr[j], k), Cv(seqcharptr[highindex], k)];
                    if (part >= 1.5)
                        seqcolptr[j][k] = shadecolour![0];
                    else if (part >= 1.0)
                        seqcolptr[j][k] = shadecolour![1];
                    else if (part >= 0.5)
                        seqcolptr[j][k] = shadecolour![2];
                    else
                        seqcolptr[j][k] = shadecolour![3];
                }
                else if (colourbyshade)
                    seqcolptr[j][k] = shadecolour![3];
                else
                    seqcolptr[j][k] = PBlack;
            }

            if (consensus)
                constr.Append(iscons ? seqcharptr[highindex][k] : '-');

            if (countforgap >= resbreak)
            {
                gapcount++;
                countforgap = 0;
            }
        }

        // after the loop k is kmax + 1 (0 for a set without columns)
        startseq = 0;
        endseq = seqperpage;
        newILstart = newILend;
        newILend = k;
        while (startseq < numseq)
        {
            if (startseq != 0)
                graph.NewPage();
            if (endseq > numseq)
                endseq = numseq;
            PrettyFillInBoxes(state, numseq, len, startseq, endseq, newILstart, newILend, numres, resbreak, boxit, boxcol, consensus, ystart, yincr);
            startseq = endseq;
            endseq += seqperpage;
        }

        if (boxit && boxcol)
            oldfg = graph.SetFgcolour(oldfg);
        graph.Close();
        return new EmbossRunResult(graph.Stdout, EmbossRunResult.Join(ctx.Messages), 0, new Dictionary<string, string>(graph.Files));
    }

    private const string AlternativeValues =
        "0:Normal collision check. (default); 1:Compares identical scores with the max score found. So if any other residue matches the identical score then a collision has occurred.; "
        + "2:If another residue has a greater than or equal to matching score and these do not match then a collision has occurred.; "
        + "3:Checks all those not in the current consensus.If any of these give a top score for matching or identical scores then a collision has occured.";

    // prettyplot_calcseqperpage
    private static int CalcSeqPerPage(float yincr, float y, bool consensus)
    {
        float yep = 1.0f;
        int numallowed = 1;
        if (!(yincr > 0.0f))
            throw new InvalidOperationException("The height of a row is not positive: prettyplot_calcseqperpage never ends.");
        while (yep > 0.0f)
        {
            yep = y - (yincr * ((float)numallowed + 2.0f + ((consensus ? 1.0f : 0.0f) * 2.0f)));
            numallowed++;
            if (numallowed > 200_000_000)
                throw new InvalidOperationException("prettyplot_calcseqperpage runs for more than the reference program is given time.");
        }

        return numallowed - 1;
    }

    // matrix[m1][m2] of the library
    private sealed class PrettyMatrix(IEmbossScoring matrix)
    {
        public float this[int m1, int m2] => matrix.Score(m1, m2);
    }

    private sealed record PrettyState(EmbossGraphDraw Graph, string[] Chars, int[][] Colours, int[][]? Boxes, int[] SeqCount, string[] Names, int NumGaps, int CharLen, bool ShowNames, bool ShowNumbers,
        System.Text.StringBuilder Constr, int[] Cvt);

    // prettyplot_fillinboxes: plots the page of the sequences seqstart ... seqend, the columns start ... end
    private static void PrettyFillInBoxes(PrettyState st, int numseq, int length, int seqstart, int seqend, int start, int end, int numres, int resbreak, bool boxit, bool boxcol, bool consensus, float ystart, float yincr)
    {
        var graph = st.Graph;
        int count = 1;
        int gapcount = 0;
        int countforgap = 0;
        int[] table = new int[16];
        float y;
        char[] res = [' '];
        string strcon = "Consensus";
        if (st.CharLen >= 0 && st.CharLen < strcon.Length)
            strcon = strcon[..st.CharLen];
        float consRows = (consensus ? 1.0f : 0.0f) * 2.0f;
        int Cv(string s, int k) => st.Cvt[s[k]];

        if (boxit && boxcol)
        {
            y = ystart - 6.0f;
            for (int k = start; k < end; k++)
            {
                if (countforgap >= resbreak)
                {
                    gapcount++;
                    countforgap = 0;
                }

                if (count >= numres + 1)
                {
                    y = y - (yincr * ((float)numseq + 2.0f + consRows));
                    if (y < yincr * ((float)numseq + 2.0f + consRows))
                        y = ystart - 6.0f;
                    count = 1;
                    gapcount = 0;
                }

                count++;
                countforgap++;
                int l = 0;
                for (int j = seqstart; j < seqend; j++, l++)
                {
                    if ((st.Boxes![j][k] & BoxColoured) != 0)
                        graph.RectFill((count + gapcount - 1.0f) + 1.0f, y - (yincr * ((float)l + 0.5f)), count + gapcount - 1.0f, y - (yincr * ((float)l - 0.5f)));
                }
            }
        }

        int oldfg = 0;              // the variable of the function: the colour set back flows from one colour to the next
        int oldcol = graph.SetFgcolour(PBlack);
        count = 0;
        gapcount = countforgap = 0;
        y = ystart - 6.0f;
        {
            graph.GetCharsize();
        }

        if (st.ShowNames)
        {
            int l = 0;
            for (int i = seqstart; i < seqend; i++, l++)
                graph.TextAtstart((float)-st.CharLen, y - (yincr * l), st.Names[i]);
            if (consensus && numseq == seqend)
                graph.TextAtstart((float)-st.CharLen, y - (yincr * ((seqend - seqstart) + 1.0f)), strcon);
        }

        int kk;
        for (kk = start; kk < end; kk++)
        {
            int k = kk;
            if (countforgap >= resbreak)
            {
                gapcount++;
                countforgap = 0;
            }

            if (count >= numres)
            {
                if (st.ShowNumbers)
                {
                    int l2 = 0;
                    for (int j = seqstart; j < seqend; j++, l2++)
                        graph.TextAtstart((float)(count + st.NumGaps) + 5.0f, y - (yincr * (float)l2), st.SeqCount[j].ToString(CultureInfo.InvariantCulture));
                    if (consensus && numseq == seqend)
                        graph.TextAtstart((float)(count + st.NumGaps) + 5.0f, y - (yincr * ((float)l2 + 1.0f)), k.ToString(CultureInfo.InvariantCulture));
                }

                y = y - (yincr * ((float)numseq + 2.0f + consRows));
                if (y < yincr * ((float)numseq + 2.0f + consRows))
                    y = ystart - 6.0f;
                count = 0;
                gapcount = 0;
                if (st.ShowNames)
                {
                    int l3 = 0;
                    for (int i = seqstart; i < seqend; i++, l3++)
                        graph.TextAtstart((float)-st.CharLen, y - (yincr * l3), st.Names[i]);
                    if (consensus && numseq == seqend)
                        graph.TextAtstart((float)-st.CharLen, y - (yincr * ((seqend - seqstart) + 1)), strcon);
                }
            }

            count++;
            countforgap++;
            if (boxit)
            {
                int l = 0;
                for (int j = seqstart; j < seqend; j++, l++)
                {
                    if (Cv(st.Chars[j], k) != 0)
                        st.SeqCount[j]++;
                    int b = st.Boxes![j][k];
                    if ((b & BoxLef) != 0)
                        graph.Line((float)(count + gapcount), y - (yincr * ((float)l + 0.5f)), (float)(count + gapcount), y - (yincr * ((float)l - 0.5f)));
                    if ((b & BoxTop) != 0)
                        graph.Line((float)(count + gapcount), y - (yincr * ((float)l - 0.5f)), (float)(count + gapcount) + 1.0f, y - (yincr * ((float)l - 0.5f)));
                    if ((b & BoxBot) != 0)
                        graph.Line((float)(count + gapcount), y - (yincr * ((float)l + 0.5f)), (float)(count + gapcount) + 1.0f, y - (yincr * ((float)l + 0.5f)));
                    if ((b & BoxRig) != 0)
                        graph.Line((float)(count + gapcount) + 1.0f, y - (yincr * ((float)l + 0.5f)), (float)(count + gapcount) + 1.0f, y - (yincr * ((float)l - 0.5f)));
                }
            }
            else if (st.ShowNumbers)
            {
                for (int j = seqstart; j < seqend; j++)
                {
                    if (Cv(st.Chars[j], k) != 0)
                        st.SeqCount[j]++;
                }
            }

            if (consensus && numseq == seqend)
            {
                res[0] = st.Constr[k];
                graph.TextAtmid(0.5f + (float)(count + gapcount), y - (yincr * ((seqend - seqstart) + 1)), new string(res));
            }
        }

        if (st.ShowNumbers)
        {
            int l = 0;
            for (int j = seqstart; j < seqend; j++, l++)
                graph.TextAtstart((float)(count + st.NumGaps) + 5.0f, y - (yincr * l), st.SeqCount[j].ToString(CultureInfo.InvariantCulture));
            if (consensus && numseq == seqend)
                graph.TextAtstart((float)(count + st.NumGaps) + 5.0f, y - (yincr * ((float)l + 1.0f)), kk.ToString(CultureInfo.InvariantCulture));
        }

        for (int i = 0; i < 16; i++)
            table[i] = -1;
        for (int i = 0; i < numseq; i++)
        {
            for (int k = 0; k < length; k++)
                table[st.Colours[i][k]] = 1;
        }

        // every colour once
        for (int w = 0; w < 16; w++)
        {
            if (table[w] > 0)
            {
                oldfg = graph.SetFgcolour(w);
                count = 0;
                gapcount = countforgap = 0;
                y = ystart - 6.0f;
                for (int k = start; k < end; k++)
                {
                    if (countforgap >= resbreak)
                    {
                        gapcount++;
                        countforgap = 0;
                    }

                    if (count >= numres)
                    {
                        y = y - (yincr * ((float)(seqend - seqstart) + 2.0f + consRows));
                        count = 0;
                        gapcount = 0;
                    }

                    count++;
                    countforgap++;
                    int l = 0;
                    for (int j = seqstart; j < seqend; j++, l++)
                    {
                        if (st.Colours[j][k] == w)
                        {
                            res[0] = Cv(st.Chars[j], k) != 0 ? st.Chars[j][k] : '-';
                            graph.TextAtmid(0.5f + (float)(count + gapcount), y - (yincr * l), new string(res));
                        }
                    }
                }
            }

            oldfg = graph.SetFgcolour(oldfg);
        }

        oldfg = graph.SetFgcolour(oldcol);
    }
}
