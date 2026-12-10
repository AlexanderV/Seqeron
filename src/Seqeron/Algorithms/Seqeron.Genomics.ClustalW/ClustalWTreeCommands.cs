// SPDX-License-Identifier: LGPL-3.0-or-later
// Derived from ClustalW 2.1 (http://www.clustal.org/), Copyright (C) Des Higgins, Julie Thompson, Toby Gibson; LGPL-3.0-or-later.
// Part of Seqeron.Genomics.ClustalW, licensed under the GNU Lesser General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.ClustalW;

/// <summary>The alignment the tree commands work on: names and residue codes as <c>Alignment</c> holds them (1-based; codes are positions in the alphabet <c>ABCDEFGHIKLMNOPQRSTUVWXYZ-</c>, a gap is 31).</summary>
internal sealed class ClustalWTreeAlignment
{
    /// <summary>The program's alphabet (<c>aminoAcidCodes</c>).</summary>
    public const string Alphabet = "ABCDEFGHIKLMNOPQRSTUVWXYZ-";

    /// <summary>The code of a gap that is part of the input (<c>gapPos2</c>).</summary>
    public const int GapCode = 31;

    public ClustalWTreeAlignment(IReadOnlyList<ClustalWSequence> sequences, bool dna)
    {
        Dna = dna;
        Count = sequences.Count;
        Names = new string[Count + 1];
        Codes = new int[Count + 1][];
        Names[0] = "";
        Codes[0] = [];
        int max = 0;
        for (int i = 1; i <= Count; i++)
        {
            var s = sequences[i - 1];
            Names[i] = s.Name;
            max = Math.Max(max, s.Name.Length);
            var codes = new int[s.Residues.Length + 1];
            for (int j = 0; j < s.Residues.Length; j++)
                codes[j + 1] = s.Residues[j] == '-' ? GapCode : Alphabet.IndexOf(s.Residues[j], StringComparison.Ordinal);
            Codes[i] = codes;
        }

        MaxNames = Math.Max(max, 10);
    }

    public bool Dna { get; }

    public int Count { get; }

    public string[] Names { get; }

    public int[][] Codes { get; }

    /// <summary>The longest name, at least 10 (<c>Alignment::getMaxNames</c>).</summary>
    public int MaxNames { get; }

    public int Length(int i) => Codes[i].Length - 1;
}

/// <summary>
/// <c>-TREE</c> and <c>-BOOTSTRAP</c> of ClustalW 2.1: <c>UnRootedClusterTree::treeFromAlignment</c> / <c>bootstrapTree</c>, <c>ClusterTree</c> (distances, percent identity, <c>compareTree</c>), <c>ClusterTreeOutput</c>
/// (<c>printPhylipTree</c>, <c>printNexusTree</c>, <c>printTree</c>) and <c>RandomGenerator</c>; the neighbour-joining arithmetic is <see cref="ClustalWAligner.ClustalWNeighborJoining"/>.
/// The streams and the files of the run are those of <see cref="ClustalWProcess"/>.
/// </summary>
internal sealed class ClustalWTreeCommands
{
    // dayhoff.h: estimated PAMs for observed distances from 75.0% to 93.0% in steps of 0.1%
    private static readonly int[] DayhoffPams =
    [
195, 196, 197, 198, 199, 200, 200, 201, 202, 203, 204, 205, 206, 207, 208,
        209, 209, 210, 211, 212, 213, 214, 215, 216, 217, 218, 219, 220, 221, 222,
        223, 224, 226, 227, 228, 229, 230, 231, 232, 233, 234, 236, 237, 238, 239,
        240, 241, 243, 244, 245, 246, 248, 249, 250, 252, 253, 254, 255, 257, 258,
        260, 261, 262, 264, 265, 267, 268, 270, 271, 273, 274, 276, 277, 279, 281,
        282, 284, 285, 287, 289, 291, 292, 294, 296, 298, 299, 301, 303, 305, 307,
        309, 311, 313, 315, 317, 319, 321, 323, 325, 328, 330, 332, 335, 337, 339,
        342, 344, 347, 349, 352, 354, 357, 360, 362, 365, 368, 371, 374, 377, 380,
        383, 386, 389, 393, 396, 399, 403, 407, 410, 414, 418, 422, 426, 430, 434,
        438, 442, 447, 451, 456, 461, 466, 471, 476, 482, 487, 493, 498, 504, 511,
        517, 524, 531, 538, 545, 553, 560, 569, 577, 586, 595, 605, 615, 626, 637,
        649, 661, 675, 688, 703, 719, 736, 754, 775, 796, 819, 845, 874, 907, 945,
        988
    ];

    private readonly ClustalWProcess _p;
    private readonly ClustalWTreeAlignment _a;
    private readonly ClustalWTreeOptions _o;
    private readonly int _n;
    private double[,] _quick = new double[0, 0];
    private int[] _bootPositions = [];
    private int[] _treeGaps = [];
    private bool _verbose;
    private ClustalWOutputFile? _clustalFile;
    private ClustalWOutputFile? _phylipFile;
    private ClustalWOutputFile? _nexusFile;
    private ClustalWOutputFile? _distFile;
    private ClustalWOutputFile? _pimFile;

    private ClustalWTreeCommands(ClustalWProcess process, ClustalWTreeAlignment alignment, ClustalWTreeOptions options)
    {
        _p = process;
        _a = alignment;
        _o = options;
        _n = alignment.Count;
    }

    /// <summary><c>Clustal::phylogeneticTree</c> (<c>-TREE</c>) with the neighbour-joining clustering.</summary>
    public static void Tree(ClustalWProcess process, ClustalWTreeAlignment alignment, ClustalWTreeOptions options)
    {
        var commands = new ClustalWTreeCommands(process, alignment, options);
        if (options.Upgma)
            commands.RootedTreeFromAlignment();
        else
            commands.TreeFromAlignment();
    }

    /// <summary><c>Clustal::bootstrapTree</c> (<c>-BOOTSTRAP</c>).</summary>
    public static void Bootstrap(ClustalWProcess process, ClustalWTreeAlignment alignment, ClustalWTreeOptions options)
        => new ClustalWTreeCommands(process, alignment, options).BootstrapTree();

    private bool ConditionsMet(int min)
    {
        if (_n < min)
        {
            _p.Error($"Alignment has only {_n.ToString(CultureInfo.InvariantCulture)} sequences");
            return false;
        }

        return true;
    }

    // ---------------------------------------------------------------------------------------------------- -TREE
    private void TreeFromAlignment()
    {
        if (!ConditionsMet(2))
            return;
        string path = ClustalWProgram.BaseName(_p.SeqName);
        try
        {
            // OutputFile::openFile in the order of openFilesForTreeFromAlignment
            if (_o.OutputClustal)
                _clustalFile = _p.Open(path, "nj", "Phylogenetic tree");
            if (_o.OutputPhylip)
                _phylipFile = _p.Open(path, "ph", "Phylogenetic tree");
            if (_o.OutputDistances)
                _distFile = _p.Open(path, "dst", "Distance matrix");
            if (_o.OutputNexus)
                _nexusFile = _p.Open(path, "tre", "Nexus tree");
            if (_o.Pim)
                _pimFile = _p.Open(path, "pim", "perc identity");

            int lenFirst = _a.Length(1);
            _bootPositions = new int[lenFirst + 2];
            for (int j = 1; j <= lenFirst; j++)
                _bootPositions[j] = j;

            int overspill = CalcQuickDistMatForAll();
            if (overspill > 0)
                OverspillMessage(overspill, _n * (_n - 1) / 2);

            if (_o.OutputClustal)
                _verbose = true;

            ClustalWNjTrace? trace = null;
            if (_o.OutputClustal || _o.OutputPhylip || _o.OutputNexus)
            {
                trace = new ClustalWNjTrace(_clustalFile != null);
                GenerateTree(trace, _clustalFile);
            }

            var saved = trace == null ? null : (int[,])trace.TreeDesc.Clone();
            if (_o.OutputPhylip && trace != null)
                PrintPhylipTree(trace, _phylipFile!, 0, []);
            if (saved != null)
                trace!.TreeDesc = saved;
            if (_o.OutputNexus && trace != null)
                PrintNexusTree(trace, _nexusFile!, 0, []);
        }
        finally
        {
            // destruction of the OutputFile locals, last declared first: pim, nexus, dist, clustal, phylip
            _p.Close(_pimFile);
            _p.Close(_nexusFile);
            _p.Close(_distFile);
            _p.Close(_clustalFile);
            _p.Close(_phylipFile);
        }
    }

    // ---------------------------------------------------------------------------------------------------- -TREE -CLUSTERING=UPGMA
    // RootedClusterTree::treeFromAlignment: the same files and distances as the neighbour-joining tree, the rooted UPGMA tree (UPGMAAlgorithm, RootedTreeOutput) instead.
    // The installed -O2 program segfaults on every UPGMA run (the -O2 probe of the user's run: 20 of 20 sets exit with -11); the output of this branch equals the -O0 build of the same Debian source on 1 800 / 1 800 sets (package
    // A2-14f-clustalw-upgma-tree, F406): the port reproduces what the program computes where it runs to the end and never crashes.
    private void RootedTreeFromAlignment()
    {
        if (!ConditionsMet(2))
            return;
        string path = ClustalWProgram.BaseName(_p.SeqName);
        try
        {
            if (_o.OutputClustal)
                _clustalFile = _p.Open(path, "nj", "Phylogenetic tree");
            if (_o.OutputPhylip)
                _phylipFile = _p.Open(path, "ph", "Phylogenetic tree");
            if (_o.OutputDistances)
                _distFile = _p.Open(path, "dst", "Distance matrix");
            if (_o.OutputNexus)
                _nexusFile = _p.Open(path, "tre", "Nexus tree");
            if (_o.Pim)
                _pimFile = _p.Open(path, "pim", "perc identity");

            int lenFirst = _a.Length(1);
            _bootPositions = new int[lenFirst + 2];
            for (int j = 1; j <= lenFirst; j++)
                _bootPositions[j] = j;

            int overspill = CalcQuickDistMatForAll();
            if (overspill > 0)
                OverspillMessage(overspill, _n * (_n - 1) / 2);

            if (_o.OutputClustal)
                _verbose = true;

            ClustalWAligner.UpgmaResult? tree = null;
            if (_o.OutputClustal || _o.OutputPhylip || _o.OutputNexus)
                tree = GenerateUpgmaTree(_clustalFile);
            if (_o.OutputPhylip && tree != null)
                PrintRootedPhylipTree(tree.Root, _phylipFile!);
            if (_o.OutputNexus && tree != null)
                PrintRootedNexusTree(tree.Root, _nexusFile!);
        }
        finally
        {
            _p.Close(_pimFile);
            _p.Close(_nexusFile);
            _p.Close(_distFile);
            _p.Close(_clustalFile);
            _p.Close(_phylipFile);
        }
    }

    // UPGMAAlgorithm::generateTree + doUPGMA with the log of the "UPGMA Method" (only when the clustal tree file is open)
    private ClustalWAligner.UpgmaResult GenerateUpgmaTree(ClustalWOutputFile? log)
    {
        var d = new double[_n, _n];
        for (int i = 0; i < _n; i++)
        {
            for (int j = 0; j < _n; j++)
                d[i, j] = _quick[i + 1, j + 1];
        }

        var s = log?.S;
        s?.Put("\n\n\t\t\tUPGMA Method\n").Put("\n\n This is a ROOTED tree\n").Put("\n Numbers in parentheses are branch lengths\n\n");
        return ClustalWAligner.ClustalWUpgmaTree(d, _n, s == null ? null : (step, node1, node2, height) =>
        {
            s.Put("\n Cycle").W(4).Put(step).Put("     = ");
            s.Put(node1.AllElements.Count > 1 ? "NODE: " : "SEQ: ").Put(node1.AllElements[0]).Put(" (");
            s.Precision = 5;
            s.W(9).Put(height).Put(") joins ");
            s.Put(node2.AllElements.Count > 1 ? "NODE: " : "SEQ: ").W(4).Put(node2.AllElements[0]).Put(" (");
            s.W(9).Put(height).Put(")");
        });
    }

    // RootedTreeOutput::printPhylipTree: two sequences print their distance twice (and no closing parenthesis), otherwise the rooted tree with the heights in the stream's default notation
    private void PrintRootedPhylipTree(ClustalWAligner.UpgmaNode root, ClustalWOutputFile file)
    {
        var s = file.S;
        if (_n == 2)
        {
            s.Put("(").Put(_a.Names[1]).Put(":");
            s.IsFixed = true;
            s.Precision = 5;
            s.Put(_quick[1, 2]).Put(",").Put(_a.Names[2]).Put(":").Put(_quick[1, 2]);
        }
        else
        {
            PhylipTraverse(s, root);
        }

        s.Put(";\n");
    }

    private void PhylipTraverse(ClustalWCxxStream s, ClustalWAligner.UpgmaNode t)
    {
        if (t.Left == null && t.Right == null)
        {
            s.Put(_a.Names[t.SeqNum]).Put(":").Put(t.Height);
            return;
        }

        s.Put("(\n");
        PhylipTraverse(s, t.Left!);
        s.Put(",\n");
        PhylipTraverse(s, t.Right!);
        s.Put("):").Put(t.Height);
    }

    // RootedTreeOutput::printNexusTree
    private void PrintRootedNexusTree(ClustalWAligner.UpgmaNode root, ClustalWOutputFile file)
    {
        var s = file.S;
        s.Put("#NEXUS\n\n").Put("BEGIN TREES;\n\n").Put("\tTRANSLATE\n");
        for (int j = 1; j < _n; j++)
            s.Put("\t\t").Put(j).Put("\t").Put(_a.Names[j]).Put(",\n");
        s.Put("\t\t").Put(_n).Put("\t").Put(_a.Names[_n]).Put("\n").Put("\t\t;\n").Put("\tUTREE PAUP_1= ");
        if (_n == 2)
        {
            s.Put("(").Put(_a.Names[1]).Put(":");
            s.IsFixed = true;
            s.Precision = 5;
            s.Put(_quick[1, 2]).Put(",").Put(_a.Names[2]).Put(":").Put(_quick[1, 2]);
        }
        else
        {
            s.Put("(");
            NexusTraverse(s, root);
        }

        s.Put(");\n").Put("\nENDBLOCK;\n");
    }

    private void NexusTraverse(ClustalWCxxStream s, ClustalWAligner.UpgmaNode t)
    {
        if (t.Left != null || t.Right != null)
        {
            s.Put("(");
            NexusTraverse(s, t.Left!);
            s.Put(",");
            NexusTraverse(s, t.Right!);
            s.Put("):").Put(t.Height);
        }
        else
        {
            s.Put(_a.Names[t.SeqNum]).Put(":").Put(t.Height);
        }
    }

    // ---------------------------------------------------------------------------------------------------- -BOOTSTRAP
    private void BootstrapTree()
    {
        if (!ConditionsMet(4))
            return;
        if (!_o.OutputClustal && !_o.OutputPhylip && !_o.OutputNexus)
        {
            _p.Error("You must select either clustal or phylip or nexus tree output format");
            return;
        }

        string path = ClustalWProgram.BaseName(_p.SeqName);
        try
        {
            if (_o.OutputClustal)
                _clustalFile = _p.Open(path, "njb", "Bootstrap output");
            if (_o.OutputPhylip)
                _phylipFile = _p.Open(path, "phb", "Bootstrap output");
            if (_o.OutputNexus)
                _nexusFile = _p.Open(path, "treb", "Bootstrap output");

            int lenFirst = _a.Length(1);
            var bootTotals = new int[_n + 1];
            _bootPositions = new int[lenFirst + 2];
            for (int j = 1; j <= lenFirst; j++)
                _bootPositions[j] = j;

            // the "standard" tree
            int overspill = CalcQuickDistMatForSubSet(false);
            if (overspill > 0)
                OverspillMessage(overspill, _n * (_n - 1) / 2);

            _treeGaps = [];
            if (_o.OutputClustal)
                _verbose = true;

            var standard = new ClustalWNjTrace(_clustalFile != null);
            GenerateTree(standard, _clustalFile);

            var rng = new ClustalWRandomGenerator((ulong)_o.Seed);
            if (_o.OutputClustal)
                PrintBootstrapHeader(_clustalFile!);

            _verbose = false;
            int totalOverspill = 0, nfails = 0;
            int len1 = _a.Length(1);
            for (int i = 1; i <= _o.Trials; i++)
            {
                for (int j = 1; j <= _a.Length(1); j++)
                    _bootPositions[j] = (int)rng.AddRand((ulong)len1) + 1;

                overspill = CalcQuickDistMatForSubSet(true);
                if (overspill > 0)
                {
                    totalOverspill += overspill;
                    nfails++;
                }

                _treeGaps = [];
                var sample = new ClustalWNjTrace(false);
                GenerateTree(sample, null);
                CompareTree(standard, sample, bootTotals);
            }

            if (nfails > 0)
                PrintErrorMessageForBootstrap(totalOverspill, _n * (_n - 1) / 2, nfails);

            int format = (int)_o.Labels;
            if (_o.OutputClustal)
                PrintTree(standard, _clustalFile!, bootTotals);

            if (_o.OutputPhylip)
            {
                var saved = (int[,])standard.TreeDesc.Clone();
                PrintPhylipTree(standard, _phylipFile!, format, bootTotals);
                standard.TreeDesc = saved;
            }

            if (_o.OutputNexus)
                PrintNexusTree(standard, _nexusFile!, format, bootTotals);
        }
        finally
        {
            // clustal, phylip, nexus declared in this order: destroyed nexus, phylip, clustal
            _p.Close(_nexusFile);
            _p.Close(_phylipFile);
            _p.Close(_clustalFile);
        }
    }

    // ---------------------------------------------------------------------------------------------------- tree
    private void GenerateTree(ClustalWNjTrace trace, ClustalWOutputFile? log)
    {
        // NJTree::generateTree works in place on the distance matrix: a copy keeps the matrix for the later users, which the program does not need
        var d = new double[_n, _n];
        for (int i = 0; i < _n; i++)
        {
            for (int j = 0; j < _n; j++)
                d[i, j] = _quick[i + 1, j + 1];
        }

        ClustalWAligner.ClustalWNeighborJoining(_n, d, null, trace);
        if (log != null && trace.Log != null)
            log.S.Text.Append(trace.Log);
    }

    private void CompareTree(ClustalWNjTrace tree1, ClustalWNjTrace tree2, int[] hits)
    {
        int n = _n;
        for (int i = 1; i <= n - 3; i++)
        {
            for (int j = 1; j <= n - 3; j++)
            {
                int nhits1 = 0, nhits2 = 0;
                for (int k = 1; k <= n; k++)
                {
                    if (tree1.TreeDesc[i, k] == tree2.TreeDesc[j, k])
                        nhits1++;
                    if (tree1.TreeDesc[i, k] != tree2.TreeDesc[j, k])
                        nhits2++;
                }

                if (nhits1 == n || nhits2 == n)
                    hits[i]++;
            }
        }
    }

    // ---------------------------------------------------------------------------------------------------- distances
    private int CalcQuickDistMatForAll()
    {
        int overspill = CalcQuickDistMatForSubSet(false);
        if (_pimFile != null && _o.Pim)
        {
            _verbose = false;
            CalcPercIdentity(_pimFile);
        }

        if (_distFile != null && _o.OutputDistances)
        {
            _verbose = false;
            overspill = _a.Dna ? DnaDistanceMatrix(_distFile) : ProtDistanceMatrix(_distFile);
            DistanceMatrixOutput(_distFile);
        }

        return overspill;
    }

    private int CalcQuickDistMatForSubSet(bool inBootLoop)
    {
        int overspill = 0;
        if (_clustalFile != null && _o.OutputClustal)
        {
            _verbose = !inBootLoop;
            overspill = _a.Dna ? DnaDistanceMatrix(_clustalFile) : ProtDistanceMatrix(_clustalFile);
        }

        if (_phylipFile != null && _o.OutputPhylip)
        {
            _verbose = false;
            overspill = _a.Dna ? DnaDistanceMatrix(_phylipFile) : ProtDistanceMatrix(_phylipFile);
        }

        if (_nexusFile != null && _o.OutputNexus)
        {
            _verbose = false;
            overspill = _a.Dna ? DnaDistanceMatrix(_nexusFile) : ProtDistanceMatrix(_nexusFile);
        }

        return overspill;
    }

    private void TreeGapDelete()
    {
        int lenFirst = _a.Length(1);
        _treeGaps = new int[Math.Max(lenFirst, 0) + 2];
        for (int posn = 1; posn <= lenFirst; posn++)
        {
            _treeGaps[posn] = 0;
            for (int seqn = 1; seqn <= _n; seqn++)
            {
                if (posn > _a.Length(seqn))
                    break;
                if (_a.Codes[seqn][posn] == ClustalWTreeAlignment.GapCode || _a.Codes[seqn][posn] == ClustalWTreeAlignment.GapCode - 1)
                {
                    _treeGaps[posn] = 1;
                    break;
                }
            }
        }
    }

    // the residue the program compares at position j of a sequence of length len: past the end it compares the array's end marker (-3) and then zeros
    private static int Residue(int[] codes, int len, int j)
    {
        if (j <= len)
            return codes[j];
        return j == len + 1 ? -3 : 0;
    }

    // ClusterTree::isAmbiguity: only A, C, G, T and U are unambiguous (the letter of the marker -3 is the character before the table, a NUL)
    private static bool IsAmbiguity(int code)
    {
        if (code < 0 || code >= ClustalWTreeAlignment.Alphabet.Length)
            return true;
        char c = ClustalWTreeAlignment.Alphabet[code];
        return c is not ('A' or 'C' or 'G' or 'T' or 'U');
    }

    // A <-> G and S(17) <-> C: the program's table of codes treats these pairs as transitions (T <-> C is not one)
    private static bool Transition(int b1, int b2) => (b1 == 0 && b2 == 6) || (b1 == 6 && b2 == 0) || (b1 == 17 && b2 == 2) || (b1 == 2 && b2 == 17);

    private static bool IsGap(int code) => code is ClustalWTreeAlignment.GapCode or ClustalWTreeAlignment.GapCode - 1;

    private int DnaDistanceMatrix(ClustalWOutputFile file)
    {
        int overspill = 0;
        TreeGapDelete();
        var s = file.S;
        if (_verbose)
        {
            s.Put("\n");
            s.Put("\n DIST   = percentage divergence (/100)");
            s.Put("\n p      = rate of transition (A <-> G; C <-> T)");
            s.Put("\n q      = rate of transversion");
            s.Put("\n Length = number of sites used in comparison");
            s.Put("\n");
            if (_o.TossGaps)
            {
                s.Put("\n All sites with gaps (in any sequence) deleted!");
                s.Put("\n");
            }

            if (_o.Kimura)
            {
                s.Put("\n Distances corrected by Kimura's 2 parameter model:");
                s.Put("\n\n Kimura, M. (1980)");
                s.Put(" A simple method for estimating evolutionary ");
                s.Put("rates of base");
                s.Put("\n substitutions through comparative studies of ");
                s.Put("nucleotide sequences.");
                s.Put("\n J. Mol. Evol., 16, 111-120.");
                s.Put("\n\n");
            }
        }

        _quick = new double[_n + 1, _n + 1];
        int lenFirst = _a.Length(1);
        for (int m = 1; m < _n; m++)
        {
            var seqM = _a.Codes[m];
            int lenM = _a.Length(m);
            for (int n = m + 1; n <= _n; n++)
            {
                var seqN = _a.Codes[n];
                int lenN = _a.Length(n);
                double p = 0.0, q = 0.0, e = 0.0, k;
                _quick[m, n] = _quick[n, m] = 0.0;
                for (int i = 1; i <= lenFirst; i++)
                {
                    int j = _bootPositions[i];
                    if (_o.TossGaps && _treeGaps[j] > 0)
                        continue;
                    int res1 = Residue(seqM, lenM, j), res2 = Residue(seqN, lenN, j);
                    if (IsGap(res1) || IsGap(res2))
                        continue;
                    if (IsAmbiguity(res1) || IsAmbiguity(res2))
                        continue;
                    e += 1.0;
                    if (res1 != res2)
                    {
                        if (Transition(res1, res2))
                            p += 1.0;
                        else
                            q += 1.0;
                    }
                }

                if (!_o.Kimura)
                {
                    if (e == 0)
                    {
                        NonOverlapping(m, n);
                        k = 0.0;
                        p = 0.0;
                        q = 0.0;
                    }
                    else
                    {
                        k = (p + q) / e;
                        p = p > 0.0 ? p / e : 0.0;
                        q = q > 0.0 ? q / e : 0.0;
                    }

                    _quick[m, n] = _quick[n, m] = k;
                    if (_verbose)
                    {
                        s.W(4).Put(m).Put(" vs.").W(4).Put(n).Put(":  DIST =  ");
                        s.W(4).IsFixed = true;
                        s.Precision = 4;
                        s.Put(k).Put("; p = ").Put(p).Put("; q = ").Put(q).Put("; length = ");
                        s.W(6).Precision = 0;
                        s.Put(e).Put("\n");
                    }
                }
                else
                {
                    if (e == 0)
                    {
                        NonOverlapping(m, n);
                        p = 0.0;
                        q = 0.0;
                    }
                    else
                    {
                        p = p > 0.0 ? p / e : 0.0;
                        q = q > 0.0 ? q / e : 0.0;
                    }

                    double a = 2.0 * p + q == 1.0 ? 0.0 : 1.0 / (1.0 - 2.0 * p - q);
                    double b = q == 0.5 ? 0.0 : 1.0 / (1.0 - 2.0 * q);
                    if (a <= 0.0 || b <= 0.0)
                    {
                        overspill++;
                        k = 3.5;
                    }
                    else
                    {
                        k = 0.5 * Math.Log(a) + 0.25 * Math.Log(b);
                    }

                    _quick[m, n] = _quick[n, m] = k;
                    if (_verbose)
                    {
                        s.W(4).Put(m).Put(" vs.").W(4).Put(n).Put(":  DIST =  ");
                        s.IsFixed = true;
                        s.Precision = 4;
                        s.Put(k).Put("; p = ").Put(p).Put("; q = ").Put(q).Put("; length = ");
                        s.W(6).Precision = 0;
                        s.Put(e).Put("\n");
                    }
                }
            }
        }

        return overspill;
    }

    private void NonOverlapping(int m, int n)
        => _p.Err.Append("\n WARNING: sequences ").Append(m.ToString(CultureInfo.InvariantCulture)).Append(" and ").Append(n.ToString(CultureInfo.InvariantCulture)).Append(" are non-overlapping\n");

    private int ProtDistanceMatrix(ClustalWOutputFile file)
    {
        int overspill = 0;
        TreeGapDelete();
        var s = file.S;
        if (_verbose)
        {
            s.Put("\n");
            s.Put("\n DIST   = percentage divergence (/100)");
            s.Put("\n Length = number of sites used in comparison");
            s.Put("\n\n");
            if (_o.TossGaps)
            {
                s.Put("\n All sites with gaps (in any sequence) deleted");
                s.Put("\n");
            }

            if (_o.Kimura)
            {
                s.Put("\n Distances up to 0.75 corrected by Kimura's empirical method:");
                s.Put("\n\n Kimura, M. (1983)");
                s.Put(" The Neutral Theory of Molecular Evolution.");
                s.Put("\n Page 75. Cambridge University Press, Cambridge, England.");
                s.Put("\n\n");
            }
        }

        _quick = new double[_n + 1, _n + 1];
        int lenSeq1 = _a.Length(1);
        for (int m = 1; m < _n; m++)
        {
            var seqM = _a.Codes[m];
            int lenM = _a.Length(m);
            for (int n = m + 1; n <= _n; n++)
            {
                var seqN = _a.Codes[n];
                int lenN = _a.Length(n);
                double p = 0.0, e = 0.0, k;
                _quick[m, n] = _quick[n, m] = 0.0;
                for (int i = 1; i <= lenSeq1; i++)
                {
                    int j = _bootPositions[i];
                    if (_o.TossGaps && _treeGaps[j] > 0)
                        continue;
                    int res1 = Residue(seqM, lenM, j), res2 = Residue(seqN, lenN, j);
                    if (IsGap(res1) || IsGap(res2))
                        continue;
                    e += 1.0;
                    if (res1 != res2)
                        p += 1.0;
                }

                k = p <= 0.0 ? 0.0 : p / e;
                if (_o.Kimura)
                {
                    if (k < 0.75)
                    {
                        if (k > 0.0)
                            k = -Math.Log(1.0 - k - (k * k / 5.0));
                    }
                    else if (k > 0.930)
                    {
                        overspill++;
                        k = 10.0;
                    }
                    else
                    {
                        double tableEntry = (k * 1000.0) - 750.0;
                        k = (double)DayhoffPams[(int)tableEntry];
                        k /= 100.0;
                    }
                }

                _quick[m, n] = _quick[n, m] = k;
                if (_verbose)
                {
                    s.W(4).Put(m).Put(" vs.").W(4).Put(n).Put("  DIST = ");
                    s.IsFixed = true;
                    s.Precision = 4;
                    s.Put(k).Put(";  length = ");
                    s.W(6).Precision = 0;
                    s.Put(e).Put("\n");
                }
            }
        }

        return overspill;
    }

    private void DistanceMatrixOutput(ClustalWOutputFile file)
    {
        var s = file.S;
        s.W(6).Put(_n);
        for (int i = 1; i <= _n; i++)
        {
            s.Put("\n");
            s.IsLeft = true;
            s.W(_a.MaxNames).Put(_a.Names[i]);
            s.Put(" ");
            for (int j = 1; j <= _n; j++)
            {
                s.Put(" ");
                s.W(6).Precision = 3;
                s.IsFixed = true;
                s.Put(_quick[i, j]);
                if (j % 8 == 0)
                {
                    if (j != _n)
                        s.Put("\n");
                    if (j != _n)
                        s.Put("          ");
                }
            }
        }
    }

    // ClusterTree::calcPercIdentity
    private void CalcPercIdentity(ClustalWOutputFile file)
    {
        var percent = new double[_n + 1, _n + 1];
        int longest = 0;
        for (int i = 1; i <= _n; i++)
            longest = Math.Max(longest, _a.Length(i));
        const int maxAa = 24;
        for (int i = 1; i <= _n; i++)
        {
            var seqI = _a.Codes[i];
            int lenI = _a.Length(i);
            for (int j = i; j <= _n; j++)
            {
                var seqJ = _a.Codes[j];
                int lenJ = _a.Length(j);
                _p.Out.Append("\n           ").Append(_a.Names[j]).Append(' ');
                float ident = 0;
                int nmatch = 0;
                for (int k = 1; k <= longest; k++)
                {
                    if (k > lenI || k > lenJ)
                        break;
                    int v1 = seqI[k], v2 = seqJ[k];
                    if (v1 < 0 || v1 > maxAa || v2 < 0 || v2 > maxAa)
                        continue;
                    if (v1 == v2)
                    {
                        ident++;
                        nmatch++;
                    }
                    else
                    {
                        nmatch++;
                    }
                }

                // ident = ident / nmatch * 100.0 with a float ident and an int nmatch: float division, double product, stored as float
                float quotient = ident / nmatch;
                ident = (float)((double)quotient * 100.0);
                percent[i, j] = ident;
                percent[j, i] = ident;
            }
        }

        var s = file.S;
        s.Put("#\n#\n#  Percent Identity  Matrix - created by Clustal2.1 \n#\n#\n");
        for (int i = 1; i <= _n; i++)
        {
            s.Put("\n ");
            s.IsLeft = false;
            s.W(5).Put(i).Put(": ");
            s.IsLeft = true;
            s.W(_a.MaxNames).Put(_a.Names[i]);
            for (int j = 1; j <= _n; j++)
            {
                s.IsLeft = false;
                s.IsFixed = true;
                s.Precision = 0;
                s.W(8).Put(percent[i, j]);
            }
        }

        s.Put("\n");
    }

    private void OverspillMessage(int overspill, int totalDists)
        => _p.Warning($"{overspill.ToString(CultureInfo.InvariantCulture)} of the distances out of a total of {totalDists.ToString(CultureInfo.InvariantCulture)}\n were out of range for the distance correction.\n\n SUGGESTIONS: 1) remove the most distant sequences\n           or 2) use the PHYLIP package\n           or 3) turn off the correction.\n Note: Use option 3 with caution! With this degree\n of divergence you will have great difficulty\n getting robust and reliable trees.\n\n");

    private void PrintBootstrapHeader(ClustalWOutputFile file)
    {
        var s = file.S;
        s.Put("\n\n\t\t\tBootstrap Confidence Limits\n\n");
        s.Put("\n Random number generator seed = ").W(7).Put(_o.Seed).Put("\n");
        s.Put("\n Number of bootstrap trials   = ").W(7).Put(_o.Trials).Put("\n");
        s.Put("\n\n Diagrammatic representation of the above tree: \n");
        s.Put("\n Each row represents 1 tree cycle;");
        s.Put(" defining 2 groups.\n");
        s.Put("\n Each column is 1 sequence; ");
        s.Put("the stars in each line show 1 group; ");
        s.Put("\n the dots show the other\n");
        s.Put("\n Numbers show occurrences in bootstrap samples.");
    }

    private void PrintErrorMessageForBootstrap(int totalOverspill, int totalDists, int nfails)
    {
        var e = _p.Err;
        e.Append("\n\n WARNING: ").Append(totalOverspill.ToString(CultureInfo.InvariantCulture)).Append(" of the distances out of a total of ").Append(totalDists.ToString(CultureInfo.InvariantCulture)).Append(" times").Append(_o.Trials.ToString(CultureInfo.InvariantCulture));
        e.Append("\n were out of range for the distance correction.");
        e.Append("\n This affected ").Append(nfails.ToString(CultureInfo.InvariantCulture)).Append(" out of ").Append(_o.Trials.ToString(CultureInfo.InvariantCulture)).Append(" bootstrap trials.");
        e.Append("\n This may not be fatal but you have been warned!").Append('\n');
        e.Append("\n SUGGESTIONS: 1) turn off the correction");
        e.Append("\n           or 2) remove the most distant sequences");
        e.Append("\n           or 3) use the PHYLIP package.\n\n");
    }

    // ---------------------------------------------------------------------------------------------------- ClusterTreeOutput
    private const int BranchLabels = 1;
    private const int NodeLabels = 2;

    private void PrintTree(ClustalWNjTrace tree, ClustalWOutputFile file, int[] totals)
    {
        var s = file.S;
        s.Put("\n");
        for (int row = 1; row <= _n - 3; row++)
        {
            s.Put(" \n");
            for (int col = 1; col <= _n; col++)
                s.Put(tree.TreeDesc[row, col] == 0 ? "*" : ".");
            if (totals[row] > 0)
                s.W(7).Put(totals[row]);
        }

        s.Put(" \n");
        for (int col = 1; col <= _n; col++)
            s.W(1).Put(tree.TreeDesc[_n - 2, col]);
        s.Put("\n");
    }

    private void PrintPhylipTree(ClustalWNjTrace tree, ClustalWOutputFile file, int bootstrap, int[] totals)
    {
        var s = file.S;
        s.IsFixed = true;
        s.Precision = 5;
        if (_n == 2)
        {
            s.Put("(").Put(_a.Names[1]).Put(":").Put(_quick[1, 2]).Put(",").Put(_a.Names[2]).Put(":").Put(_quick[1, 2]).Put(");");
            return;
        }

        s.Put("(\n");
        for (int flag = 1; flag <= 3; flag++)
        {
            int oldRow = TwoWaySplit(tree, s, _n - 2, flag, bootstrap, totals);
            s.Put(":").Put(tree.LeftBranch[_n - 3 + flag]);
            if (flag < 3)
            {
                if (bootstrap == BranchLabels && oldRow > 0 && totals[oldRow] > 0)
                    s.Put("[").Put(totals[oldRow]).Put("]");
                s.Put(",\n");
            }
            else
            {
                if (bootstrap == BranchLabels && oldRow > 0 && totals[oldRow] > 0)
                    s.Put("[").Put(totals[oldRow]).Put("]");
            }
        }

        s.Put(")");
        if (bootstrap == NodeLabels)
            s.Put("TRICHOTOMY");
        s.Put(";\n");
    }

    private int TwoWaySplit(ClustalWNjTrace tree, ClustalWCxxStream s, int startRow, int flag, int bootstrap, int[] totals)
    {
        var td = tree.TreeDesc;
        int newRow = 0, testCol = 0;
        if (startRow != _n - 2)
            s.Put("(\n");
        for (int col = 1; col <= _n; col++)
        {
            if (td[startRow, col] == flag)
            {
                testCol = col;
                break;
            }
        }

        bool singleSeq = true;
        for (int row = startRow - 1; row >= 1; row--)
        {
            if (td[row, testCol] == 1)
            {
                singleSeq = false;
                newRow = row;
                break;
            }
        }

        if (singleSeq)
        {
            td[startRow, testCol] = 0;
            s.Put(_a.Names[testCol]);
            if (startRow == _n - 2)
                return 0;
            s.Put(":").Put(tree.LeftBranch[startRow]).Put(",\n");
        }
        else
        {
            for (int col = 1; col <= _n; col++)
            {
                if (td[startRow, col] == 1 && td[newRow, col] == 1)
                    td[startRow, col] = 0;
            }

            int oldRow = TwoWaySplit(tree, s, newRow, 1, bootstrap, totals);
            if (startRow == _n - 2)
                return newRow;
            s.Put(":").Put(tree.LeftBranch[startRow]);
            if (bootstrap == BranchLabels && totals[oldRow] > 0)
                s.Put("[").Put(totals[oldRow]).Put("]");
            s.Put(",\n");
        }

        for (int col = 1; col <= _n; col++)
        {
            if (td[startRow, col] == flag)
            {
                testCol = col;
                break;
            }
        }

        singleSeq = true;
        newRow = 0;
        for (int row = startRow - 1; row >= 1; row--)
        {
            if (td[row, testCol] == 1)
            {
                singleSeq = false;
                newRow = row;
                break;
            }
        }

        if (singleSeq)
        {
            td[startRow, testCol] = 0;
            s.Put(_a.Names[testCol]);
            s.Put(":").Put(tree.RightBranch[startRow]).Put(")\n");
        }
        else
        {
            for (int col = 1; col <= _n; col++)
            {
                if (td[startRow, col] == 1 && td[newRow, col] == 1)
                    td[startRow, col] = 0;
            }

            int oldRow = TwoWaySplit(tree, s, newRow, 1, bootstrap, totals);
            s.Put(":").Put(tree.RightBranch[startRow]);
            if (bootstrap == BranchLabels && totals[oldRow] > 0)
                s.Put("[").Put(totals[oldRow]).Put("]");
            s.Put(")\n");
        }

        if (bootstrap == NodeLabels && totals[startRow] > 0)
            s.Put(totals[startRow]);
        return startRow;
    }

    private void PrintNexusTree(ClustalWNjTrace tree, ClustalWOutputFile file, int bootstrap, int[] totals)
    {
        var s = file.S;
        s.Put("#NEXUS\n\n");
        s.Put("BEGIN TREES;\n\n");
        s.Put("\tTRANSLATE\n");
        for (int i = 1; i < _n; i++)
            s.Put("\t\t").Put(i).Put("\t").Put(_a.Names[i]).Put(",\n");
        s.Put("\t\t").Put(_n).Put("\t").Put(_a.Names[_n]).Put("\n");
        s.Put("\t\t;\n");
        s.Put("\tUTREE PAUP_1= ");
        s.IsFixed = true;
        s.Precision = 5;
        if (_n == 2)
        {
            s.Put("(").Put(1).Put(":").Put(_quick[1, 2]).Put(",").Put(2).Put(":").Put(_quick[1, 2]).Put(")");
        }
        else
        {
            s.Put("(");
            for (int flag = 1; flag <= 3; flag++)
            {
                int oldRow = TwoWaySplitNexus(tree, s, _n - 2, flag, bootstrap, totals);
                s.Put(":").Put(tree.LeftBranch[_n - 3 + flag]);
                if (bootstrap == BranchLabels && oldRow > 0 && totals[oldRow] > 0)
                    s.Put("[").Put(totals[oldRow]).Put("]");
                if (flag < 3)
                    s.Put(",");
            }

            s.Put(")");
            if (bootstrap == NodeLabels)
                s.Put("TRICHOTOMY");
            s.Put(";");
        }

        s.Put("\nENDBLOCK;\n");
    }

    private int TwoWaySplitNexus(ClustalWNjTrace tree, ClustalWCxxStream s, int startRow, int flag, int bootstrap, int[] totals)
    {
        var td = tree.TreeDesc;
        int newRow = 0, testCol = 0;
        if (startRow != _n - 2)
            s.Put("(");
        for (int col = 1; col <= _n; col++)
        {
            if (td[startRow, col] == flag)
            {
                testCol = col;
                break;
            }
        }

        bool singleSeq = true;
        for (int row = startRow - 1; row >= 1; row--)
        {
            if (td[row, testCol] == 1)
            {
                singleSeq = false;
                newRow = row;
                break;
            }
        }

        if (singleSeq)
        {
            td[startRow, testCol] = 0;
            s.Put(testCol);
            if (startRow == _n - 2)
                return 0;
            s.Put(":").Put(tree.LeftBranch[startRow]).Put(",");
        }
        else
        {
            for (int col = 1; col <= _n; col++)
            {
                if (td[startRow, col] == 1 && td[newRow, col] == 1)
                    td[startRow, col] = 0;
            }

            int oldRow = TwoWaySplitNexus(tree, s, newRow, 1, bootstrap, totals);
            if (startRow == _n - 2)
                return newRow;
            s.Put(":").Put(tree.LeftBranch[startRow]);
            if (bootstrap == BranchLabels && totals[oldRow] > 0)
                s.Put("[").Put(totals[oldRow]).Put("]");
            s.Put(",");
        }

        for (int col = 1; col <= _n; col++)
        {
            if (td[startRow, col] == flag)
            {
                testCol = col;
                break;
            }
        }

        singleSeq = true;
        newRow = 0;
        for (int row = startRow - 1; row >= 1; row--)
        {
            if (td[row, testCol] == 1)
            {
                singleSeq = false;
                newRow = row;
                break;
            }
        }

        if (singleSeq)
        {
            td[startRow, testCol] = 0;
            s.Put(testCol);
            s.Put(":").Put(tree.RightBranch[startRow]).Put(")");
        }
        else
        {
            for (int col = 1; col <= _n; col++)
            {
                if (td[startRow, col] == 1 && td[newRow, col] == 1)
                    td[startRow, col] = 0;
            }

            int oldRow = TwoWaySplitNexus(tree, s, newRow, 1, bootstrap, totals);
            s.Put(":").Put(tree.RightBranch[startRow]);
            if (bootstrap == BranchLabels && totals[oldRow] > 0)
                s.Put("[").Put(totals[oldRow]).Put("]");
            s.Put(")");
        }

        if (bootstrap == NodeLabels && totals[startRow] > 0)
            s.Put(totals[startRow]);
        return startRow;
    }
}
