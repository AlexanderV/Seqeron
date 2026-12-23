using System.Text;

namespace Seqeron.Genomics.MolTools;

/// <summary>Modified nucleosides of therapeutic mRNA.</summary>
public enum ModifiedNucleoside
{
    /// <summary>Pseudouridine (parent base U).</summary>
    Pseudouridine,
    /// <summary>N1-methylpseudouridine (parent base U).</summary>
    N1MethylPseudouridine,
    /// <summary>5-methylcytidine (parent base C).</summary>
    FiveMethylcytidine,
    /// <summary>5-methoxyuridine (parent base U).</summary>
    FiveMethoxyuridine,
}

/// <summary>A modified nucleoside at a 0-based position of an RNA sequence.</summary>
public readonly record struct NucleosideModification(int Position, ModifiedNucleoside Nucleoside);

/// <summary>
/// Result of <see cref="MrnaModifiedNucleosides.CalculateFreeEnergy"/>: <c>Modified = Unmodified + Delta</c> (kcal/mol).
/// <c>ReplacedStacks</c>/<c>ReplacedTerminals</c> count the Turner terms replaced by Hudson 2013 terms,
/// <c>UnparameterisedStacks</c> the stacks with a Psi pair that Table 3 does not cover (kept at the Turner value).
/// </summary>
public sealed record ModifiedFreeEnergy(
    double Unmodified, double Delta, double Modified, int ReplacedStacks, int ReplacedTerminals, int UnparameterisedStacks);

/// <summary>
/// Modified nucleosides (Psi, m1Psi, m5C, 5moU) of an mRNA: sequence representation (full / partial substitution) and the
/// effect of Psi-A pairs on base-pairing thermodynamics (Hudson et al. 2013 nearest-neighbour stack substitution on the
/// Turner 2004 energy of <see cref="RnaSecondaryStructure"/>). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// Sources: Hudson GA, Bloomingdale RJ, Znosko BM (2013) RNA 19:1474 (doi:10.1261/rna.039610.113); KarikO et al. (2008)
/// Mol Ther 16:1833; Andries et al. (2015) J Control Release 217:337; Miles et al. (2026) Mol Ther Nucleic Acids.
/// Thermodynamics exist only for Psi at 37 C; other nucleosides throw <see cref="NotSupportedException"/> (no opened source).
/// </remarks>
public static class MrnaModifiedNucleosides
{
    private const double BodyKelvin = 310.15;
    private const double TerminalUaNndb = 0.45; // Turner2004Parameters.TerminalAuGuPenalty

    /// <summary>Parent (unmodified) base: U for Psi, m1Psi and 5moU; C for m5C.</summary>
    public static char ParentBase(ModifiedNucleoside nucleoside) => nucleoside switch
    {
        ModifiedNucleoside.FiveMethylcytidine => 'C',
        ModifiedNucleoside.Pseudouridine or ModifiedNucleoside.N1MethylPseudouridine or ModifiedNucleoside.FiveMethoxyuridine => 'U',
        _ => throw new ArgumentOutOfRangeException(nameof(nucleoside)),
    };

    private static string Normalize(string rna)
    {
        string s = rna.ToUpperInvariant().Replace('T', 'U');
        if (s.Contains('P'))
            throw new ArgumentException("'P' is the ViennaRNA notation of pseudouridine, not a nucleotide: pass U and list the modification.", nameof(rna));
        return s;
    }

    /// <summary>
    /// Marks a fraction of the parent bases (all for 1.0, none for 0) with <paramref name="nucleoside"/>; count =
    /// round-half-away(fraction x N), positions chosen by a seeded partial Fisher-Yates shuffle, returned in increasing order.
    /// </summary>
    public static IReadOnlyList<NucleosideModification> Substitute(string rna, ModifiedNucleoside nucleoside, double fraction = 1.0, int seed = 0)
    {
        ArgumentNullException.ThrowIfNull(rna);
        if (double.IsNaN(fraction) || fraction < 0.0 || fraction > 1.0)
            throw new ArgumentOutOfRangeException(nameof(fraction), "The fraction of modified nucleosides must lie in [0, 1].");

        char parent = ParentBase(nucleoside);
        string s = Normalize(rna);
        var sites = new List<int>();
        for (int i = 0; i < s.Length; i++)
            if (s[i] == parent) sites.Add(i);

        int count = (int)Math.Round(fraction * sites.Count, MidpointRounding.AwayFromZero);
        if (count < sites.Count)
        {
            var rng = new Random(seed);
            for (int i = 0; i < count; i++)
            {
                int j = rng.Next(i, sites.Count);
                (sites[i], sites[j]) = (sites[j], sites[i]);
            }
            sites = sites.GetRange(0, count);
            sites.Sort();
        }
        return sites.Select(p => new NucleosideModification(p, nucleoside)).ToList();
    }

    /// <summary>Checks position in range, parent base match and one modification per position.</summary>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A position lies outside the sequence.</exception>
    /// <exception cref="ArgumentException">Parent base mismatch or duplicate position.</exception>
    public static void ValidateModifications(string rna, IReadOnlyList<NucleosideModification> mods)
    {
        ArgumentNullException.ThrowIfNull(rna);
        ArgumentNullException.ThrowIfNull(mods);
        string s = Normalize(rna);
        var seen = new HashSet<int>();
        foreach (var m in mods)
        {
            if (m.Position < 0 || m.Position >= s.Length)
                throw new ArgumentOutOfRangeException(nameof(mods), $"Position {m.Position} is outside the sequence (0..{s.Length - 1}).");
            if (s[m.Position] != ParentBase(m.Nucleoside))
                throw new ArgumentException($"{m.Nucleoside} at position {m.Position} requires parent base {ParentBase(m.Nucleoside)}, found {s[m.Position]}.", nameof(mods));
            if (!seen.Add(m.Position))
                throw new ArgumentException($"Position {m.Position} is modified more than once.", nameof(mods));
        }
    }

    /// <summary>Text notation with the ViennaRNA one-letter codes P (Psi), 1 (m1Psi), ? (m5C); 5moU has no code.</summary>
    /// <exception cref="NotSupportedException">5moU has no one-letter code.</exception>
    public static string ToModifiedString(string rna, IReadOnlyList<NucleosideModification> mods)
    {
        ValidateModifications(rna, mods);
        char[] c = Normalize(rna).ToCharArray();
        foreach (var m in mods)
            c[m.Position] = m.Nucleoside switch
            {
                ModifiedNucleoside.Pseudouridine => 'P',
                ModifiedNucleoside.N1MethylPseudouridine => '1',
                ModifiedNucleoside.FiveMethylcytidine => '?',
                _ => throw new NotSupportedException("5-methoxyuridine has no one-letter code in the ViennaRNA modified-base notation."),
            };
        return new string(c);
    }

    /// <summary>Inverse of <see cref="ToModifiedString"/>.</summary>
    public static (string Rna, IReadOnlyList<NucleosideModification> Modifications) ParseModifiedString(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var sb = new StringBuilder(text.Length);
        var mods = new List<NucleosideModification>();
        for (int i = 0; i < text.Length; i++)
        {
            char ch = text[i];
            switch (ch)
            {
                case 'P': sb.Append('U'); mods.Add(new(i, ModifiedNucleoside.Pseudouridine)); break;
                case '1': sb.Append('U'); mods.Add(new(i, ModifiedNucleoside.N1MethylPseudouridine)); break;
                case '?': sb.Append('C'); mods.Add(new(i, ModifiedNucleoside.FiveMethylcytidine)); break;
                case 'p':
                    throw new ArgumentException("Lower-case 'p' is not a modified-base code; the ViennaRNA codes are P, 1 and ?.", nameof(text));
                default: sb.Append(char.ToUpperInvariant(ch) == 'T' ? 'U' : char.ToUpperInvariant(ch)); break;
            }
        }
        return (sb.ToString(), mods);
    }

    private static void RequirePseudouridineOnly(IReadOnlyList<NucleosideModification> mods)
    {
        foreach (var m in mods)
            if (m.Nucleoside != ModifiedNucleoside.Pseudouridine)
                throw new NotSupportedException(
                    $"No experimental nearest-neighbour parameters were opened for {m.Nucleoside}; only pseudouridine (Hudson et al. 2013, Table 3) is parameterised.");
    }

    private static char Comp(char c) => c switch { 'A' => 'U', 'U' => 'A', 'G' => 'C', 'C' => 'G', 'P' => 'A', _ => '?' };

    /// <summary>
    /// Free energy of a stack of two adjacent pairs (strand-1 base, strand-2 base each; 'P' = Psi): the Table 3 value when a Psi
    /// doublet is found (either strand), else the Watson-Crick Turner/Xia value (Psi-free doublets only), else NaN.
    /// </summary>
    private static double Doublet((char Top, char Bottom) p1, (char Top, char Bottom) p2, out bool psi)
    {
        string k1 = $"{p1.Top}{p2.Top}/{p1.Bottom}{p2.Bottom}";
        string k2 = $"{p2.Bottom}{p1.Bottom}/{p2.Top}{p1.Top}";
        psi = false;
        if (MrnaModifiedNucleosideParameters.PseudouridineStackEnergies.TryGetValue(k1, out double v)
            || MrnaModifiedNucleosideParameters.PseudouridineStackEnergies.TryGetValue(k2, out v))
        {
            psi = true;
            return v;
        }
        if (k1.Contains('P')) return double.NaN;
        return Turner2004Parameters.StackingEnergies.TryGetValue(k1, out v)
            || Turner2004Parameters.StackingEnergies.TryGetValue(k2, out v) ? v : double.NaN;
    }

    private static (char, char) Unmod((char Top, char Bottom) p) => (p.Top == 'P' ? 'U' : p.Top, p.Bottom == 'P' ? 'U' : p.Bottom);

    private static bool IsPsiPair((char Top, char Bottom) p) => p.Top == 'P' || p.Bottom == 'P';

    /// <summary>
    /// Duplex dG37 (kcal/mol) of a top strand 5'-3' with its perfect complement (Hudson et al. 2013, Eq. 5):
    /// 4.09 + sum of nearest-neighbour stacks (Psi-A from Table 3, Watson-Crick from <see cref="Turner2004Parameters"/>) +
    /// end penalties (0.31 for a terminal Psi-A pair, 0.45 for a terminal U-A pair).
    /// </summary>
    /// <exception cref="NotSupportedException">A modification other than pseudouridine.</exception>
    public static double PredictDuplexFreeEnergy(string topStrand5to3, IReadOnlyList<NucleosideModification> mods)
    {
        ArgumentNullException.ThrowIfNull(topStrand5to3);
        ArgumentNullException.ThrowIfNull(mods);
        ValidateModifications(topStrand5to3, mods);
        RequirePseudouridineOnly(mods);
        char[] top = Normalize(topStrand5to3).ToCharArray();
        if (top.Length < 2) throw new ArgumentException("A duplex needs at least two base pairs.", nameof(topStrand5to3));
        foreach (var m in mods) top[m.Position] = 'P';
        var pairs = new (char Top, char Bottom)[top.Length];
        for (int i = 0; i < top.Length; i++)
        {
            char b = Comp(top[i]);
            if (b == '?') throw new ArgumentException("Only A, C, G and U can form the duplex.", nameof(topStrand5to3));
            pairs[i] = (top[i], b);
        }

        double dg = MrnaModifiedNucleosideParameters.DuplexInitiation;
        for (int i = 0; i + 1 < pairs.Length; i++)
        {
            double v = Doublet(pairs[i], pairs[i + 1], out _);
            if (double.IsNaN(v)) throw new ArgumentException($"No stacking parameter for the doublet at position {i}.", nameof(topStrand5to3));
            dg += v;
        }
        foreach (var end in new[] { pairs[0], pairs[^1] })
        {
            if (IsPsiPair(end)) dg += MrnaModifiedNucleosideParameters.PseudouridineTerminalPenalty;
            else if ((end.Top == 'A' && end.Bottom == 'U') || (end.Top == 'U' && end.Bottom == 'A')) dg += TerminalUaNndb;
        }
        return dg;
    }

    /// <summary>
    /// Free energy of a given structure with Psi: the Turner 2004 energy (Psi read as U, <see cref="RnaSecondaryStructure.CalculateFreeEnergy"/>)
    /// plus the substitution of every stack (and single-nucleotide bulge, whose Turner energy is the stack of its two pairs) that
    /// contains a Psi-A pair next to a Watson-Crick pair by its Table 3 value and of every helix end closed by a Psi-A pair
    /// (exterior loop, multiloop, hairpin, interior loop other than 1x1, bulge &gt; 1) by 0.31 instead of 0.45 (Hudson et al. 2013; the replacement
    /// ViennaRNA 2.8.0 performs). Un-parameterised Psi contexts keep the Turner value and are counted.
    /// </summary>
    /// <param name="temperature">Only 310.15 K (Table 3 is a 37 C table).</param>
    /// <exception cref="NotSupportedException">A modification other than pseudouridine.</exception>
    public static ModifiedFreeEnergy CalculateFreeEnergy(
        string rna, string dotBracket, IReadOnlyList<NucleosideModification> mods, double temperature = BodyKelvin)
    {
        ArgumentNullException.ThrowIfNull(rna);
        ArgumentNullException.ThrowIfNull(dotBracket);
        ArgumentNullException.ThrowIfNull(mods);
        if (double.IsNaN(temperature) || Math.Abs(temperature - BodyKelvin) > 1e-9)
            throw new ArgumentOutOfRangeException(nameof(temperature), "Hudson et al. 2013 Table 3 is a 37 C (310.15 K) table.");
        ValidateModifications(rna, mods);
        RequirePseudouridineOnly(mods);

        string s = Normalize(rna);
        double unmodified = RnaSecondaryStructure.CalculateFreeEnergy(s, dotBracket, temperature);
        if (mods.Count == 0) return new ModifiedFreeEnergy(unmodified, 0.0, unmodified, 0, 0, 0);

        char[] c = s.ToCharArray();
        foreach (var m in mods) c[m.Position] = 'P';

        int n = c.Length;
        var partner = new int[n];
        Array.Fill(partner, -1);
        var open = new Stack<int>();
        for (int i = 0; i < n; i++)
        {
            if (dotBracket[i] == '(') open.Push(i);
            else if (dotBracket[i] == ')') { int j = open.Pop(); partner[i] = j; partner[j] = i; }
        }

        double delta = 0.0;
        int stacks = 0, terminals = 0, unparam = 0;

        void Terminal(int i, int j)
        {
            var p = (c[i], c[j]);
            if (IsPsiPair(p) && (p.Item1 == 'A' || p.Item2 == 'A'))
            {
                delta += MrnaModifiedNucleosideParameters.PseudouridineTerminalPenalty - TerminalUaNndb;
                terminals++;
            }
        }

        // branches directly enclosed by a pair (i, j), or by the exterior loop (i = -1, j = n)
        List<(int, int)> Branches(int i, int j)
        {
            var list = new List<(int, int)>();
            int k = i + 1;
            while (k < j)
            {
                if (partner[k] > k) { list.Add((k, partner[k])); k = partner[k]; }
                k++;
            }
            return list;
        }

        foreach (var (k, l) in Branches(-1, n)) Terminal(k, l);
        for (int i = 0; i < n; i++)
        {
            if (partner[i] <= i) continue;
            int j = partner[i];
            var br = Branches(i, j);
            if (br.Count == 0)
            {
                Terminal(i, j); // hairpin loop
            }
            else if (br.Count == 1 && (br[0].Item1 - i - 1) + (j - br[0].Item2 - 1) <= 1)
            {
                // stack, or single-nucleotide bulge (the Turner bulge-1 energy is the stack of the two pairs as if the bulge were absent)
                var p1 = (c[i], c[j]);
                var p2 = (c[br[0].Item1], c[br[0].Item2]);
                if (!IsPsiPair(p1) && !IsPsiPair(p2)) continue;
                double v = Doublet(p1, p2, out bool psi);
                if (!psi) { unparam++; continue; }
                delta += v - Doublet(Unmod(p1), Unmod(p2), out _);
                stacks++;
            }
            else if (br.Count == 1 && br[0].Item1 - i == 2 && j - br[0].Item2 == 2)
            {
                // 1x1 interior loop: its Turner energy is tabulated as a whole (int11) and ViennaRNA 2.8.0 does not touch the end term there
            }
            else
            {
                // interior loop, bulge > 1 or multiloop: every helix end facing the loop (closing pair and enclosed branches)
                Terminal(i, j);
                foreach (var (k, l) in br) Terminal(k, l);
            }
        }

        delta = Math.Round(delta, 6);
        return new ModifiedFreeEnergy(unmodified, delta, unmodified + delta, stacks, terminals, unparam);
    }

    /// <summary>
    /// Structure = <see cref="RnaSecondaryStructure.CalculateMfeStructure"/> of the unmodified sequence, energy by
    /// <see cref="CalculateFreeEnergy"/> (an upper bound of the true modified MFE).
    /// </summary>
    public static ModifiedFreeEnergy EvaluateMfeStructure(string rna, IReadOnlyList<NucleosideModification> mods)
    {
        ArgumentNullException.ThrowIfNull(rna);
        ArgumentNullException.ThrowIfNull(mods);
        ValidateModifications(rna, mods);
        RequirePseudouridineOnly(mods);
        string s = Normalize(rna);
        return CalculateFreeEnergy(s, RnaSecondaryStructure.CalculateMfeStructure(s).DotBracket, mods);
    }
}
