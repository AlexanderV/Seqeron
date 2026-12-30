using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// A nearest-neighbour parameter set of <see cref="RnaSecondaryStructure"/>: the model argument of its energy and
/// folding entry points. Immutable and thread-safe. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// <list type="bullet">
/// <item><see cref="Turner2004"/> (the default of every method without this argument): NNDB Turner 2004 with the NNDB
/// loop rules.</item>
/// <item><see cref="Turner1999"/>: Turner 1999 (Mathews, Sabina, Zuker &amp; Turner 1999, J Mol Biol 288:911) as
/// distributed with the ViennaRNA Package: its <c>rna_turner1999.par</c>, bundled unchanged. That file is under the
/// ViennaRNA licence, not this library's MIT licence (<c>Resources/ViennaRNA/NOTICE.md</c>: authors, citation,
/// conditions).</item>
/// <item><see cref="ParseViennaRnaParameterFile"/>: any caller-supplied parameter file in the ViennaRNA
/// "RNAfold parameter file v2.0" format.</item>
/// </list>
/// <para>
/// <see cref="Turner1999"/> and every parsed set are evaluated with the loop rules of the ViennaRNA 2.x energy model
/// (<c>-d2</c>): no coaxial stacking, no special G·U closure, no all-C hairpin term, no special-C bulge, no bulge
/// degeneracy, no 5'GGUC/3'CUGG three-stack; special hairpins are total loop energies; loops longer than 30 nt are
/// extrapolated from the size-30 value with <c>lxc·ln(n/30)</c> truncated to 0.01 kcal/mol; the multiloop is
/// a + b·unpaired + c·branches. Temperatures other than 37 °C rescale every term with its enthalpy,
/// ΔG(T) = ΔH − (ΔH − ΔG₃₇)·T/310.15 K (a term whose enthalpy is 0 is purely entropic). The partition-function and
/// accessibility entry points form their Boltzmann factors as ViennaRNA does by default (<c>pf_smooth</c>): dangle and
/// exterior / multibranch mismatch energies are smoothed and long-loop extrapolations are not truncated.
/// </para>
/// </remarks>
public sealed class RnaEnergyParameters
{
    private const string Turner1999Resource = "Seqeron.Genomics.Analysis.Resources.ViennaRNA.rna_turner1999.par";
    private const int CacheLimit = 16;

    private static readonly Lazy<RnaEnergyParameters> Turner2004Set = new(() => new RnaEnergyParameters("turner2004", null));
    private static readonly Lazy<RnaEnergyParameters> Turner1999Set = new(() =>
        new RnaEnergyParameters("turner1999", ViennaParameterTables.Parse(ReadResource(Turner1999Resource))));

    private readonly ViennaParameterTables? _tables; // null = the built-in Turner 2004 model
    private readonly object _cacheLock = new();
    private readonly Dictionary<(double Kelvin, bool Ensemble), TurnerModel> _cache = new();
    private TurnerModel? _at37;

    private RnaEnergyParameters(string name, ViennaParameterTables? tables)
    {
        Name = name;
        _tables = tables;
    }

    /// <summary>The NNDB Turner 2004 set and rules: the default model of the library.</summary>
    public static RnaEnergyParameters Turner2004 => Turner2004Set.Value;

    /// <summary>The Turner 1999 set of ViennaRNA (see the class remarks for its licence), evaluated with the ViennaRNA 2.x loop rules (see the class remarks).</summary>
    public static RnaEnergyParameters Turner1999 => Turner1999Set.Value;

    /// <summary>"turner2004", "turner1999", or the name given to <see cref="ParseViennaRnaParameterFile"/>.</summary>
    public string Name { get; }

    /// <summary>
    /// Reads a parameter set from the text of a ViennaRNA 2.x parameter file ("## RNAfold parameter file v2.0").
    /// </summary>
    /// <param name="content">The file text. All energy, enthalpy, NINIO, ML_params and Misc sections are required;
    /// Triloops / Tetraloops / Hexaloops are optional (absent or empty = no special loops of that size).</param>
    /// <param name="name">Name reported by <see cref="Name"/>.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="FormatException">The header, a section name, a section length or a value is invalid
    /// (the ViennaRNA symbolic values INF, DEF = -50 and NST = 0 are accepted; the reader tokens <c>*</c> and <c>x</c>,
    /// which keep a ViennaRNA program default, are not), or the closing <c>#END</c> line is missing.</exception>
    public static RnaEnergyParameters ParseViennaRnaParameterFile(string content, string name = "custom")
    {
        ArgumentNullException.ThrowIfNull(content);
        ArgumentNullException.ThrowIfNull(name);
        return new RnaEnergyParameters(name, ViennaParameterTables.Parse(content));
    }

    /// <inheritdoc />
    public override string ToString() => Name;

    // The model at a temperature (Kelvin, already validated). ensemble: the energies of the Boltzmann factors, which for a
    // parameter-file set differ from the MFE energies as ViennaRNA's do (pf_smooth); the Turner 2004 set has one model.
    internal TurnerModel ModelAt(double kelvin, bool ensemble = false)
    {
        if (_tables is null)
            return TurnerModel.ForTemperature(kelvin);

        lock (_cacheLock)
        {
            if (kelvin == TurnerModel.ReferenceTemperatureKelvin && !ensemble)
                return _at37 ??= new TurnerModel(_tables, kelvin);
            if (!_cache.TryGetValue((kelvin, ensemble), out var model))
            {
                if (_cache.Count > CacheLimit) _cache.Clear();
                _cache[(kelvin, ensemble)] = model = new TurnerModel(_tables, kelvin, ensemble);
            }
            return model;
        }
    }

    private static string ReadResource(string resource)
    {
        using var stream = typeof(RnaEnergyParameters).Assembly.GetManifestResourceStream(resource)
            ?? throw new InvalidOperationException($"Missing embedded resource '{resource}'.");
        using var reader = new StreamReader(stream, Encoding.UTF8);
        return reader.ReadToEnd();
    }
}

/// <summary>
/// The tables of one ViennaRNA-format parameter file in dcal/mol, in file order: pair types 1..7 (CG GC GU UG AU UA
/// non-standard) are indices 0..6, base codes are N A C G U = 0..4 (int22: A C G U = 0..3, types CG..UA only).
/// </summary>
internal sealed class ViennaParameterTables
{
    /// <summary>ViennaRNA <c>INF</c>.</summary>
    public const int Inf = 10_000_000;

    public const int Types = 7, CanonicalTypes = 6, Bases = 5, LoopEntries = 31;

    private const string Header = "## RNAfold parameter file v2.0";

    public required int[] Stack, StackH, MismatchHairpin, MismatchHairpinH, MismatchInterior, MismatchInteriorH;
    public required int[] Mismatch1n, Mismatch1nH, Mismatch23, Mismatch23H, MismatchMulti, MismatchMultiH;
    public required int[] MismatchExterior, MismatchExteriorH, Dangle5, Dangle5H, Dangle3, Dangle3H;
    public required int[] Int11, Int11H, Int21, Int21H, Int22, Int22H;
    public required int[] Hairpin, HairpinH, Bulge, BulgeH, Interior, InteriorH;
    public required int Ninio, NinioH, MaxNinio, MlBase, MlBaseH, MlClosing, MlClosingH, MlIntern, MlInternH;
    public required int TerminalAu, TerminalAuH;
    public required double Lxc;
    public required (string Loop, int G, int H)[] SpecialHairpins;

    public static ViennaParameterTables Parse(string content)
    {
        var sections = Split(content);

        int[] Take(string section, int count)
        {
            if (!sections.Remove(section, out var tokens))
                throw new FormatException($"Parameter file: section '# {section}' is missing.");
            if (tokens.Count != count)
                throw new FormatException($"Parameter file: section '# {section}' has {tokens.Count} values, expected {count}.");
            var values = new int[count];
            for (int k = 0; k < count; k++) values[k] = Integer(tokens[k], section);
            return values;
        }

        const int pairs = Types * Types, mismatch = Types * Bases * Bases, dangle = Types * Bases;
        const int int11 = pairs * Bases * Bases, int21 = int11 * Bases, int22 = CanonicalTypes * CanonicalTypes * 256;

        int[] ninio = Take("NINIO", 3);
        int[] ml = Take("ML_params", 6);

        if (!sections.Remove("Misc", out var misc) || misc.Count < 4)
            throw new FormatException("Parameter file: section '# Misc' is missing or short.");
        // DuplexInit, dH, TerminalAU, dH [, lxc [, dH]]: the intermolecular initiation is not used by single-strand folding.
        // ViennaRNA's distributed rna_turner2004.par has no lxc; its reader then keeps the built-in lxc37.
        double lxc = 107.856; // dcal/mol, ViennaRNA energy_const.h lxc37
        if (misc.Count > 4 && (!double.TryParse(misc[4], NumberStyles.Float, CultureInfo.InvariantCulture, out lxc) || !double.IsFinite(lxc)))
            throw new FormatException($"Parameter file: invalid lxc value '{misc[4]}'.");

        var special = new List<(string, int, int)>();
        foreach (var (section, size) in new[] { ("Triloops", 5), ("Tetraloops", 6), ("Hexaloops", 8) })
        {
            if (!sections.Remove(section, out var tokens)) continue;
            if (tokens.Count % 3 != 0)
                throw new FormatException($"Parameter file: section '# {section}' must hold 'loop energy enthalpy' rows.");
            for (int k = 0; k < tokens.Count; k += 3)
            {
                string loop = tokens[k].ToUpperInvariant().Replace('T', 'U');
                if (loop.Length != size || loop.AsSpan().IndexOfAnyExcept("ACGU") >= 0)
                    throw new FormatException($"Parameter file: '{tokens[k]}' is not a {size}-nucleotide entry of '# {section}'.");
                special.Add((loop, Integer(tokens[k + 1], section), Integer(tokens[k + 2], section)));
            }
        }

        var tables = new ViennaParameterTables
        {
            Stack = Take("stack", pairs),
            StackH = Take("stack_enthalpies", pairs),
            MismatchHairpin = Take("mismatch_hairpin", mismatch),
            MismatchHairpinH = Take("mismatch_hairpin_enthalpies", mismatch),
            MismatchInterior = Take("mismatch_interior", mismatch),
            MismatchInteriorH = Take("mismatch_interior_enthalpies", mismatch),
            Mismatch1n = Take("mismatch_interior_1n", mismatch),
            Mismatch1nH = Take("mismatch_interior_1n_enthalpies", mismatch),
            Mismatch23 = Take("mismatch_interior_23", mismatch),
            Mismatch23H = Take("mismatch_interior_23_enthalpies", mismatch),
            MismatchMulti = Take("mismatch_multi", mismatch),
            MismatchMultiH = Take("mismatch_multi_enthalpies", mismatch),
            MismatchExterior = Take("mismatch_exterior", mismatch),
            MismatchExteriorH = Take("mismatch_exterior_enthalpies", mismatch),
            Dangle5 = Take("dangle5", dangle),
            Dangle5H = Take("dangle5_enthalpies", dangle),
            Dangle3 = Take("dangle3", dangle),
            Dangle3H = Take("dangle3_enthalpies", dangle),
            Int11 = Take("int11", int11),
            Int11H = Take("int11_enthalpies", int11),
            Int21 = Take("int21", int21),
            Int21H = Take("int21_enthalpies", int21),
            Int22 = Take("int22", int22),
            Int22H = Take("int22_enthalpies", int22),
            Hairpin = Take("hairpin", LoopEntries),
            HairpinH = Take("hairpin_enthalpies", LoopEntries),
            Bulge = Take("bulge", LoopEntries),
            BulgeH = Take("bulge_enthalpies", LoopEntries),
            Interior = Take("interior", LoopEntries),
            InteriorH = Take("interior_enthalpies", LoopEntries),
            Ninio = ninio[0],
            NinioH = ninio[1],
            MaxNinio = ninio[2],
            MlBase = ml[0],
            MlBaseH = ml[1],
            MlClosing = ml[2],
            MlClosingH = ml[3],
            MlIntern = ml[4],
            MlInternH = ml[5],
            TerminalAu = Integer(misc[2], "Misc"),
            TerminalAuH = Integer(misc[3], "Misc"),
            Lxc = lxc,
            SpecialHairpins = special.ToArray(),
        };

        if (sections.Count > 0)
            throw new FormatException($"Parameter file: unsupported section '# {sections.Keys.First()}'.");
        return tables;
    }

    private static int Integer(string token, string section)
    {
        // ViennaRNA's symbolic values: INF (forbidden), DEF (-50, the value its writer abbreviates) and NST (0).
        if (token == "INF") return Inf;
        if (token == "DEF") return -50;
        if (token == "NST") return 0;
        if (int.TryParse(token, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int value))
            return value;
        throw new FormatException($"Parameter file: invalid value '{token}' in section '# {section}'.");
    }

    // /* comments */ replaced by a space, in one linear pass; an unterminated comment is kept (and then rejected).
    // Comments are /* … */ and may span lines, but never a section header: ViennaRNA reads line by line and skips text
    // outside the sections, so its dna_mathews2004.par, with a comment line ending in "/*", loses nothing there.
    private static string StripComments(string content)
    {
        var text = new System.Text.StringBuilder(content.Length);
        int from = 0;
        while (true)
        {
            int open = content.IndexOf("/*", from, StringComparison.Ordinal);
            if (open < 0) break;
            int close = content.IndexOf("*/", open + 2, StringComparison.Ordinal);
            int header = content.IndexOf("\n# ", open + 2, StringComparison.Ordinal);
            bool endsAtLine = header >= 0 && (close < 0 || header < close);
            if (close < 0 && !endsAtLine) break; // unterminated: left in place, and rejected by the reader
            text.Append(content, from, open - from).Append(' ');
            from = endsAtLine ? content.IndexOf('\n', open) : close + 2;
        }
        return text.Append(content, from, content.Length - from).ToString();
    }

    // Section name -> whitespace-separated tokens, comments removed; "#END" is required, what follows it is ignored.
    private static Dictionary<string, List<string>> Split(string content)
    {
        string text = StripComments(content);
        using var reader = new StringReader(text);
        string? line = reader.ReadLine();
        if (line is null || !line.TrimStart('\uFEFF').StartsWith(Header, StringComparison.Ordinal))
            throw new FormatException($"Parameter file: the first line must be '{Header}'.");

        var sections = new Dictionary<string, List<string>>(StringComparer.Ordinal);
        List<string>? current = null;
        bool ended = false;
        while ((line = reader.ReadLine()) is not null)
        {
            line = line.Trim();
            if (line.Length == 0) continue;
            if (line.StartsWith('#'))
            {
                string name = line.TrimStart('#').Trim();
                if (name == "END")
                {
                    ended = true;
                    break;
                }
                // ViennaRNA 2.8 writes "internal" where earlier 2.x releases wrote "interior".
                name = name.Replace("internal", "interior", StringComparison.Ordinal);
                current = [];
                if (!sections.TryAdd(name, current))
                    throw new FormatException($"Parameter file: section '# {name}' occurs twice.");
                continue;
            }
            if (current is null)
                throw new FormatException("Parameter file: values before the first section.");
            current.AddRange(line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries));
        }
        if (!ended)
            throw new FormatException("Parameter file: '#END' is missing (truncated file?).");
        return sections;
    }
}
