using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// Structure features of the microPred pre-miRNA classifier (Batuwita R, Palade V. 2009, "microPred: effective
/// classification of pre-miRNAs for human miRNA gene prediction", Bioinformatics 25(8):989-995,
/// doi:10.1093/bioinformatics/btp107) that are not plain folding energies: <c>dF</c> (the RNA tree-graph Fiedler value
/// of the package's <c>RNAspectral</c> step) and <c>dS</c>, <c>dS/L</c> (entropy change of the <c>melt.pl</c> step).
/// Clean-room: the closed <c>RNAspectral.exe</c> and the UNAfold 3.x sources / <c>*.DH</c> tables were never read or
/// used; see <see cref="CalculateMicroPredFiedlerValue"/> and <see cref="CalculateMicroPredEntropy"/> for how each
/// value is defined and how well it reproduces the package's own output.
/// </summary>
public static partial class MiRnaAnalyzer
{
    /// <summary>
    /// A lone base pair (a stacked run of length one) between two single-nucleotide loops on opposite or equal sides: the
    /// loop pairs after which the package's graph builder treats the pair as broken, i.e. as unpaired, so that the two
    /// small loops merge into one (counted) loop. The other combinations of small loops keep the pair inside the stem.
    /// Derived from the 1973 package outputs shipped with SMIRP/HuntMi (see <see cref="CalculateMicroPredFiedlerValue"/>).
    /// </summary>
    private static readonly HashSet<((int, int), (int, int))> MicroPredBrokenLonePairContexts = new()
    {
        ((0, 1), (0, 1)),
        ((1, 0), (1, 0)),
        ((1, 0), (1, 1)),
    };

    /// <summary>
    /// <c>dF</c> of microPred: the second smallest eigenvalue (Fiedler value, algebraic connectivity; Fiedler 1973,
    /// Czechoslovak Math. J. 23:298) of the Laplacian L = D − A of the RNA tree graph of a secondary structure.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Graph (Gan, Pasquali &amp; Schlick 2003 style "RNA as graphs": loops are vertices, helices are edges): one vertex for
    /// the exterior loop, one for every hairpin loop, every multiloop, and every bulge / interior loop with more than one
    /// unpaired nucleotide on at least one side; a helix between two vertices is an edge. A one-nucleotide bulge or a 1×1
    /// mismatch is absorbed into its helix, and helices of fewer than two base pairs (a lone pair, possibly bridged by such
    /// small loops) are removed, which merges the loops on both sides of them, except that an outermost lone pair that
    /// includes position 0 is kept. A structure without any helix has a single vertex; its dF is 0 by Fiedler's convention.
    /// </para>
    /// <para>
    /// Provenance and accuracy: the package binary <c>RNAspectral.exe</c> is closed, so the rule above was reverse-engineered
    /// from its output and is NOT taken from its code: the SMIRP / HuntMi repository ships RNAfold structures and the
    /// resulting <c>dF</c> for 1973 hairpins (691 + 500 + 282 + 500). The rule reproduces all 1973 values (|Δ| &lt; 1e-5; the
    /// package prints six decimals). Three classes of a lone pair inside a stem between two one-nucleotide loops are
    /// decided from 6–16 observed hairpins each; combinations never observed in the data (e.g. 1-nt bulge on the 3' side
    /// followed by a 1-nt bulge on the 5' side) keep the pair, which is a guess.
    /// </para>
    /// </remarks>
    /// <param name="dotBracket">Nested structure in dot-bracket notation (any bracket family, but no crossing pairs).</param>
    /// <returns>The Fiedler value; 2 for a single helix closed by a hairpin; 0 when the graph has one vertex.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="dotBracket"/> is null.</exception>
    /// <exception cref="ArgumentException">The structure is unbalanced or contains crossing base pairs (a pseudoknot).</exception>
    public static double CalculateMicroPredFiedlerValue(string dotBracket)
        => MicroPredTreeGraph(dotBracket).Fiedler;

    /// <summary>
    /// Vertices, edges and Fiedler value of the microPred RNA tree graph (see <see cref="CalculateMicroPredFiedlerValue"/>).
    /// The package's <c>RNAspectral</c> reports the vertex count as "loops" and the edge count as "stems"; they enter the
    /// MFEI2, MFEI3 and base-pair-per-stem features.
    /// </summary>
    private static (int Vertices, int Edges, double Fiedler) MicroPredTreeGraph(string dotBracket)
    {
        ArgumentNullException.ThrowIfNull(dotBracket);
        if (!RnaSecondaryStructure.TryParseDotBracket(dotBracket, out var pairs))
            throw new ArgumentException("Dot-bracket string is not balanced.", nameof(dotBracket));

        int n = dotBracket.Length;
        var partner = new int[n];
        Array.Fill(partner, -1);
        foreach (var (a, b) in pairs)
        {
            partner[a] = b;
            partner[b] = a;
        }
        if (!IsNested(partner))
            throw new ArgumentException("The structure contains crossing base pairs; microPred graphs are defined for nested structures.", nameof(dotBracket));

        RepeatUntilStable(partner, BreakLonePairs);
        RepeatUntilStable(partner, RemoveShortStems);

        var edges = new List<(int, int)>();
        int vertexCount = 0;
        BuildLoopTree(partner, 0, n - 1, -1, true, ref vertexCount, edges);
        if (vertexCount < 2)
            return (vertexCount, edges.Count, 0.0);

        var laplacian = new double[vertexCount, vertexCount];
        foreach (var (u, v) in edges)
        {
            laplacian[u, v] -= 1.0;
            laplacian[v, u] -= 1.0;
            laplacian[u, u] += 1.0;
            laplacian[v, v] += 1.0;
        }
        return (vertexCount, edges.Count, StatisticsHelper.SymmetricEigenvalues(laplacian)[1]);
    }

    /// <summary>Temperature of the microPred thermodynamic features, 37 °C (<c>melt.pl</c>: <c>273.15 + $temp</c>).</summary>
    private const double MicroPredTemperatureKelvin = 310.15;

    // Half width (K) of the central difference that extracts the enthalpy from the temperature-rescaled energy model.
    private const double MicroPredEnthalpyStepKelvin = 1.0;

    /// <summary>
    /// Enthalpy change ΔH° (kcal/mol) of a secondary structure at 37 °C in the library's Turner 2004 model: the
    /// energy model rescales every term with its published enthalpy, ΔG(T) = ΔH − (ΔH − ΔG₃₇)·T/310.15 K (ViennaRNA
    /// <c>RESCALE_dG</c>; enthalpies of Turner 2004 = NNDB / Lu, Turner &amp; Mathews 2006, NAR 34:4912), so ΔG is linear
    /// in T and ΔH = ΔG(T) − T·dΔG/dT is read off a central difference of
    /// <see cref="RnaSecondaryStructure.CalculateFreeEnergy"/> at 37 ± 1 K without any additional parameter table.
    /// </summary>
    /// <param name="sequence">RNA (or DNA; T read as U).</param>
    /// <param name="dotBracket">Structure in <c>.()</c> notation of the same length (see <see cref="RnaSecondaryStructure.CalculateFreeEnergy"/>).</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The structure is not valid for the sequence (see <see cref="RnaSecondaryStructure.CalculateFreeEnergy"/>).</exception>
    public static double CalculateMicroPredEnthalpy(string sequence, string dotBracket)
    {
        double low = MicroPredTemperatureKelvin - MicroPredEnthalpyStepKelvin;
        double high = MicroPredTemperatureKelvin + MicroPredEnthalpyStepKelvin;
        double gLow = RnaSecondaryStructure.CalculateFreeEnergy(sequence, dotBracket, low);
        double gHigh = RnaSecondaryStructure.CalculateFreeEnergy(sequence, dotBracket, high);
        double slope = (gHigh - gLow) / (high - low);                 // dΔG/dT = −ΔS
        return gLow - low * slope;                                    // ΔH = ΔG + TΔS
    }

    /// <summary>
    /// <c>dS</c> of microPred (cal/(mol·K)): the entropy change of folding at 37 °C, exactly the package's
    /// <c>melt.pl</c> formula dS = 1000·(ΔH − ΔG)/310.15 with ΔG = <see cref="RnaSecondaryStructure.CalculateFreeEnergy"/> of the
    /// structure at 37 °C and ΔH = <see cref="CalculateMicroPredEnthalpy"/>.
    /// </summary>
    /// <remarks>
    /// The package took ΔG from the UNAfold 3.6 MFE structure and ΔH from <c>ct-energy -s DH</c> (Turner 1999 enthalpies).
    /// Neither the UNAfold sources nor its <c>*.DH</c> tables are used here (RPI academic licence); the NNDB publishes no
    /// Turner 1999 enthalpy tables (the 1999 pages list ΔG° only, checked 2026-12), so the library's own Turner 2004
    /// enthalpies are used. The value is therefore a statistical counterpart of the package's feature, not bit-identical;
    /// agreement with the 1973 package outputs on the package's own structures is stated in the unit report
    /// (<c>docs/Validation/review-2026-09/B13.md</c>, F58).
    /// </remarks>
    /// <param name="sequence">RNA (or DNA; T read as U).</param>
    /// <param name="dotBracket">Structure in <c>.()</c> notation of the same length.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The structure is not valid for the sequence.</exception>
    public static double CalculateMicroPredEntropy(string sequence, string dotBracket)
    {
        double enthalpy = CalculateMicroPredEnthalpy(sequence, dotBracket);
        double freeEnergy = RnaSecondaryStructure.CalculateFreeEnergy(sequence, dotBracket, MicroPredTemperatureKelvin);
        return 1000.0 * (enthalpy - freeEnergy) / MicroPredTemperatureKelvin;
    }

    /// <summary>
    /// <c>dS/L</c> of microPred: <see cref="CalculateMicroPredEntropy"/> divided by the sequence length.
    /// </summary>
    /// <exception cref="ArgumentException">Empty sequence, or the structure is not valid for it.</exception>
    public static double CalculateMicroPredEntropyPerLength(string sequence, string dotBracket)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        if (sequence.Length == 0)
            throw new ArgumentException("Sequence must not be empty.", nameof(sequence));
        return CalculateMicroPredEntropy(sequence, dotBracket) / sequence.Length;
    }

    /// <summary>The microPred structure features of one hairpin.</summary>
    /// <param name="Sequence">Normalised RNA sequence.</param>
    /// <param name="DotBracket">The structure the features refer to.</param>
    /// <param name="FreeEnergy">ΔG° at 37 °C of that structure (kcal/mol).</param>
    /// <param name="Enthalpy">ΔH° (kcal/mol), see <see cref="CalculateMicroPredEnthalpy"/>.</param>
    /// <param name="Df">dF, see <see cref="CalculateMicroPredFiedlerValue"/>.</param>
    /// <param name="Ds">dS (cal/(mol·K)).</param>
    /// <param name="DsPerLength">dS/L.</param>
    public readonly record struct MicroPredStructureFeatures(
        string Sequence, string DotBracket, double FreeEnergy, double Enthalpy, double Df, double Ds, double DsPerLength);

    /// <summary>
    /// dF, dS and dS/L of a hairpin; with <paramref name="dotBracket"/> omitted the structure is the canonical Turner 2004
    /// MFE fold (<see cref="RnaSecondaryStructure.CalculateMfeStructure"/>; the package used RNAfold 1.x / UNAfold, whose
    /// structures differ for a minority of hairpins).
    /// </summary>
    /// <param name="sequence">RNA (or DNA; T read as U), non-empty.</param>
    /// <param name="dotBracket">Optional structure (nested, <c>.()</c>) of the same length.</param>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    /// <exception cref="ArgumentException">Empty sequence or invalid structure.</exception>
    public static MicroPredStructureFeatures ComputeMicroPredStructureFeatures(string sequence, string? dotBracket = null)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        if (sequence.Length == 0)
            throw new ArgumentException("Sequence must not be empty.", nameof(sequence));
        string rna = sequence.ToUpperInvariant().Replace('T', 'U');
        dotBracket ??= RnaSecondaryStructure.CalculateMfeStructure(rna).DotBracket;

        double g = RnaSecondaryStructure.CalculateFreeEnergy(rna, dotBracket, MicroPredTemperatureKelvin);
        double h = CalculateMicroPredEnthalpy(rna, dotBracket);
        double ds = 1000.0 * (h - g) / MicroPredTemperatureKelvin;
        return new MicroPredStructureFeatures(rna, dotBracket, g, h, CalculateMicroPredFiedlerValue(dotBracket), ds, ds / rna.Length);
    }

    private static void RepeatUntilStable(int[] partner, Func<int[], bool> pass)
    {
        bool changed;
        do
            changed = pass(partner);
        while (changed);
    }

    private static bool IsNested(int[] partner)
    {
        var open = new Stack<int>();
        for (int k = 0; k < partner.Length; k++)
        {
            if (partner[k] > k)
                open.Push(k);
            else if (partner[k] >= 0 && (open.Count == 0 || open.Pop() != partner[k]))
                return false;
        }
        return true;
    }

    // Child helices (outer pairs) of the region [i, j].
    private static List<(int I, int J)> MicroPredChildren(int[] partner, int i, int j)
    {
        var children = new List<(int, int)>();
        for (int k = i; k <= j;)
        {
            if (partner[k] > k)
            {
                children.Add((k, partner[k]));
                k = partner[k] + 1;
            }
            else
                k++;
        }
        return children;
    }

    // Merged stems: a pair plus the pairs reached through single-child loops with at most one unpaired nucleotide per side
    // (stacked pairs, 1-nt bulges, 1x1 mismatches). Links[k] = (left, right) unpaired counts between Pairs[k] and Pairs[k+1].
    private static List<(List<(int I, int J)> Pairs, List<(int Left, int Right)> Links)> MicroPredStems(int[] partner)
    {
        var stems = new List<(List<(int, int)>, List<(int, int)>)>();
        void Walk(int i, int j)
        {
            foreach (var child in MicroPredChildren(partner, i, j))
            {
                var pairs = new List<(int, int)> { child };
                var links = new List<(int, int)>();
                while (true)
                {
                    var (x, y) = pairs[^1];
                    var inner = MicroPredChildren(partner, x + 1, y - 1);
                    if (inner.Count != 1)
                        break;
                    int left = inner[0].I - x - 1, right = y - 1 - inner[0].J;
                    if (Math.Max(left, right) > 1)
                        break;
                    links.Add((left, right));
                    pairs.Add(inner[0]);
                }
                stems.Add((pairs, links));
                Walk(pairs[^1].Item1 + 1, pairs[^1].Item2 - 1);
            }
        }
        Walk(0, partner.Length - 1);
        return stems;
    }

    private static bool IsStacked((int I, int J) outer, (int I, int J) inner)
        => inner.I == outer.I + 1 && inner.J == outer.J - 1;

    // One simultaneous pass: delete the lone pairs inside a merged stem whose two neighbouring small loops form a broken context.
    private static bool BreakLonePairs(int[] partner)
    {
        var doomed = new List<(int, int)>();
        foreach (var (pairs, links) in MicroPredStems(partner))
            for (int k = 1; k < pairs.Count - 1; k++)
            {
                bool lone = !IsStacked(pairs[k - 1], pairs[k]) && !IsStacked(pairs[k], pairs[k + 1]);
                if (lone && MicroPredBrokenLonePairContexts.Contains((links[k - 1], links[k])))
                    doomed.Add(pairs[k]);
            }
        foreach (var (a, b) in doomed)
            partner[a] = partner[b] = -1;
        return doomed.Count > 0;
    }

    // One simultaneous pass: delete merged stems without a stacked run of >= 2 pairs (lone pairs, possibly bridged by small
    // loops), except a stem whose outer pair starts at position 0.
    private static bool RemoveShortStems(int[] partner)
    {
        bool changed = false;
        var doomed = new List<(int, int)>();
        foreach (var (pairs, _) in MicroPredStems(partner))
        {
            bool hasRun = false;
            for (int k = 1; k < pairs.Count && !hasRun; k++)
                hasRun = IsStacked(pairs[k - 1], pairs[k]);
            if (!hasRun && pairs[0].I != 0)
                doomed.AddRange(pairs);
        }
        foreach (var (a, b) in doomed)
        {
            partner[a] = partner[b] = -1;
            changed = true;
        }
        return changed;
    }

    // Loop tree of the cleaned structure: returns via 'edges' the helices between the vertex loops. 'parent' is the nearest
    // vertex loop above the region [i, j] (-1 for the exterior loop, which is always a vertex).
    private static void BuildLoopTree(int[] partner, int i, int j, int parent, bool isExterior, ref int vertexCount, List<(int, int)> edges)
    {
        var children = MicroPredChildren(partner, i, j);
        bool isVertex = isExterior
            || children.Count != 1
            || Math.Max(children[0].I - i, j - children[0].J) >= 2;
        int self = parent;
        if (isVertex)
        {
            self = vertexCount++;
            if (parent >= 0)
                edges.Add((self, parent));
        }
        foreach (var (a, b) in children)
        {
            int x = a, y = b;
            while (x + 1 < y - 1 && partner[x + 1] == y - 1)
            {
                x++;
                y--;
            }
            BuildLoopTree(partner, x + 1, y - 1, self, false, ref vertexCount, edges);
        }
    }
}
