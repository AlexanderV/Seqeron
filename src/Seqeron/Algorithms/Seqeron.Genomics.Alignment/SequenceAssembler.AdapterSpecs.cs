using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-TRIM-001 (B10 R3-WP9) — cutadapt adapter specification notation: `-a/-g/-b SPEC` with `name=`, `;parameters`,
// `ADAPTER1...ADAPTER2` linked adapters, `...ADAPTER` / `ADAPTER...`, `X{n}` repeats and `file:` / `^file:` / `file$:` FASTA lists.
// Port of cutadapt v5.2/main `src/cutadapt/parser.py` (parse_search_parameters, expand_braces, _normalize_ellipsis,
// AdapterSpecification.parse, make_adapters_from_one_specification, make_adapter, _make_linked_adapter, _make_not_linked_adapter,
// read_adapters_fasta), read as text from raw.githubusercontent.com. Oracle: tools/review/oracles/B10/adapter_trim_oracle.py.
public static partial class SequenceAssembler
{
    /// <summary>cutadapt command-line option that supplied an adapter: <c>-a</c> (3'), <c>-g</c> (5') or <c>-b</c> (5'/3').</summary>
    public enum AdapterOption
    {
        /// <summary><c>-a</c>: 3' adapter.</summary>
        Back,
        /// <summary><c>-g</c>: 5' adapter.</summary>
        Front,
        /// <summary><c>-b</c>: 5' or 3' adapter.</summary>
        Anywhere,
    }

    /// <summary>
    /// Parses the argument of one cutadapt <c>-a</c>/<c>-g</c>/<c>-b</c> option into adapter specifications:
    /// <c>[name=]ADAPTER[;parameters]</c> (restrictions <c>^</c> <c>$</c> <c>X</c>, repeats <c>N{5}</c>), linked adapters <c>A...B</c>
    /// (also <c>...B</c> for <c>-a</c>, <c>A...</c> for <c>-a</c>/<c>-g</c>) and <c>file:PATH[;parameters]</c>, <c>^file:PATH</c>
    /// (<c>-g</c>), <c>file$:PATH</c> (<c>-a</c>) FASTA lists (one adapter per record, named by the first word of the header, a record's own
    /// parameters override the file's, which override the global ones).
    /// </summary>
    /// <remarks>
    /// Parameters: <c>e</c>/<c>max_errors</c>/<c>error_rate</c>/<c>max_error_rate</c>, <c>o</c>/<c>min_overlap</c>, <c>indels</c>, <c>noindels</c>,
    /// <c>anywhere</c>, <c>rightmost</c>, <c>required</c>, <c>optional</c> (the last two only for linked adapters). Linked adapters: with <c>-a</c> only
    /// anchored/non-internal parts are required, with <c>-g</c> both are; a parameter overrides this. In a FASTA file only <c>e</c>, <c>o</c>, <c>indels</c>,
    /// <c>noindels</c>, <c>required</c> and <c>optional</c> are valid file-level parameters (cutadapt passes the others on to constructors that reject them).
    /// </remarks>
    /// <param name="spec">The option argument.</param>
    /// <param name="option">Which option carried it.</param>
    /// <param name="readFile">Returns the text of the FASTA file for a <c>file:</c> path (default: <see cref="File.ReadAllText(string)"/>).</param>
    /// <returns>One specification per adapter (a FASTA file yields one per record).</returns>
    /// <exception cref="ArgumentException">Malformed specification (unknown/duplicate/contradicting parameter, bad placement restriction or brace repeat, anchored adapter with a minimum overlap, …).</exception>
    public static IReadOnlyList<IAdapterSpec> ParseAdapters(string spec, AdapterOption option, Func<string, string>? readFile = null)
    {
        ArgumentNullException.ThrowIfNull(spec);
        var result = new List<IAdapterSpec>();
        if (spec.StartsWith("file:", StringComparison.Ordinal) || spec.StartsWith("^file:", StringComparison.Ordinal) || spec.StartsWith("file$:", StringComparison.Ordinal))
        {
            string prefix = "", suffix = "";
            if (spec.StartsWith('^')) { spec = spec[1..]; prefix = "^"; }
            else if (spec.StartsWith("file$:", StringComparison.Ordinal)) { spec = "file:" + spec[6..]; suffix = "$"; }
            string rest = spec[5..];
            int semi = rest.IndexOf(';');
            string path = semi < 0 ? rest : rest[..semi];
            var fileParams = SearchParams.Parse(semi < 0 ? "" : rest[(semi + 1)..]);
            if (fileParams.Anywhere || fileParams.Rightmost)
                throw new ArgumentException("'anywhere' and 'rightmost' cannot be file-level search parameters.", nameof(spec));
            string text = (readFile ?? File.ReadAllText)(path);
            foreach (var (name, sequence) in ReadAdaptersFasta(text))
                result.Add(MakeAdapter(prefix + sequence + suffix, option, fileParams, name));
        }
        else
            result.Add(MakeAdapter(spec, option, default, null));
        return result;
    }

    /// <summary>
    /// Reads an adapter FASTA (cutadapt <c>read_adapters_fasta</c>, dnaio <c>FastaReader</c>): per record the first word of the header
    /// (or <c>null</c> for an empty header) and the concatenated sequence lines; lines are stripped, blank and <c>#</c> comment lines are skipped.
    /// </summary>
    /// <exception cref="ArgumentException">The text does not start with <c>&gt;</c>.</exception>
    public static IReadOnlyList<(string? Name, string Sequence)> ReadAdaptersFasta(string fastaText)
    {
        ArgumentNullException.ThrowIfNull(fastaText);
        var records = new List<(string? Name, string Sequence)>();
        string? name = null;
        StringBuilder? sb = null;
        // dnaio FastaReader: universal newlines (\n, \r\n, lone \r), every line stripped, blank lines and '#' comment lines skipped anywhere.
        foreach (var raw in fastaText.Replace("\r\n", "\n").Replace('\r', '\n').Split('\n'))
        {
            string line = raw.Trim();
            if (line.Length == 0 || line[0] == '#')
                continue;
            if (line[0] == '>')
            {
                if (sb is not null)
                    records.Add((name, sb.ToString()));
                var words = line[1..].Split((char[]?)null, 2, StringSplitOptions.RemoveEmptyEntries);
                name = words.Length > 0 ? words[0] : null;
                sb = new StringBuilder();
            }
            else
            {
                if (sb is null)
                    throw new ArgumentException("FASTA file expected to start with '>'.", nameof(fastaText));
                sb.Append(line);
            }
        }

        if (sb is not null)
            records.Add((name, sb.ToString()));
        return records;
    }

    /// <summary>cutadapt <c>parser.py expand_braces</c>: <c>x{n}</c> → n × x (0 ≤ n ≤ 10000).</summary>
    /// <exception cref="ArgumentException">Unterminated or misplaced brace expression.</exception>
    public static string ExpandBraces(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        var result = new StringBuilder();
        int state = 0; // 0 = start/after '}', 1 = after text, 2 = after '{', 3 = number read
        int count = 0;
        foreach (var s in Regex.Split(sequence, "([{}])"))
        {
            if (s.Length == 0)
                continue;
            switch (state)
            {
                case 0:
                    if (s == "{") throw new ArgumentException("\"{\" must be used after a character");
                    if (s == "}") throw new ArgumentException("\"}\" cannot be used here");
                    state = 1; result.Append(s);
                    break;
                case 2:
                    if (!int.TryParse(s, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out count))
                        throw new ArgumentException($"invalid literal for int(): '{s}'");
                    if (count is < 0 or > 10000) throw new ArgumentException($"Value {count} invalid");
                    state = 3;
                    break;
                case 3:
                    if (s != "}") throw new ArgumentException("\"}\" expected");
                    char last = result[^1];
                    result.Length--;
                    result.Append(last, count);
                    state = 0;
                    break;
                default:
                    if (s != "{") throw new ArgumentException("Expected \"{\"");
                    state = 2;
                    break;
            }
        }

        if (state is 2 or 3)
            throw new ArgumentException("Unterminated expression");
        return result.ToString();
    }

    // ---- parser.py parse_search_parameters ------------------------------------------------------------------------------
    private readonly record struct SearchParams(double? MaxErrors, int? MinOverlap, bool? Indels, bool? Required, bool Anywhere, bool Rightmost)
    {
        public static SearchParams Parse(string spec)
        {
            var seen = new HashSet<string>();
            double? maxErrors = null; int? minOverlap = null; bool? indels = null; bool? required = null; bool anywhere = false, rightmost = false;
            bool optional = false, requiredFlag = false, noindels = false, indelsFlag = false;
            foreach (var rawField in spec.Split(';'))
            {
                string field = rawField.Trim();
                if (field.Length == 0)
                    continue;
                int eq = field.IndexOf('=');
                string key = (eq < 0 ? field : field[..eq]).Trim();
                string value = eq < 0 ? "" : field[(eq + 1)..];
                if (eq >= 0 && value.Length == 0)
                    throw new ArgumentException($"No value given for key '{key}'");
                key = key switch
                {
                    "e" or "error_rate" or "max_error_rate" or "max_errors" => "max_errors",
                    "o" or "min_overlap" => "min_overlap",
                    "anywhere" or "required" or "optional" or "indels" or "noindels" or "rightmost" => key,
                    _ => throw new ArgumentException($"Unknown parameter '{key}'"),
                };
                value = value.Trim();
                bool isFlagValue = true;
                double number = 1;
                if (value.Length > 0)
                {
                    if (!double.TryParse(value, NumberStyles.Float, CultureInfo.InvariantCulture, out number))
                        throw new ArgumentException($"could not convert string to number: '{value}'");
                    isFlagValue = number != 0;
                }

                if (!seen.Add(key))
                    throw new ArgumentException($"Key '{key}' specified twice");
                switch (key)
                {
                    case "max_errors": maxErrors = value.Length == 0 ? 1 : number; break;
                    case "min_overlap":
                        if (value.Length == 0 || number != Math.Floor(number)) throw new ArgumentException("min_overlap must be an integer");
                        minOverlap = (int)number;
                        break;
                    case "anywhere": anywhere = isFlagValue; break;
                    case "rightmost": rightmost = isFlagValue; break;
                    case "required": requiredFlag = true; required = isFlagValue; break;
                    case "optional": optional = true; break;
                    case "indels": indelsFlag = true; indels = isFlagValue; break;
                    case "noindels": noindels = true; break;
                }
            }

            if (optional && requiredFlag)
                throw new ArgumentException("'optional' and 'required' cannot be specified at the same time");
            if (indelsFlag && noindels)
                throw new ArgumentException("'indels' and 'noindels' cannot be specified at the same time");
            if (optional) required = false;
            if (noindels) indels = false;
            return new SearchParams(maxErrors, minOverlap, indels, required, anywhere, rightmost);
        }

        /// <summary>Entries of <paramref name="over"/> win (dict.update).</summary>
        public SearchParams Merge(SearchParams over) => new(over.MaxErrors ?? MaxErrors, over.MinOverlap ?? MinOverlap, over.Indels ?? Indels,
            over.Required ?? Required, over.Anywhere || Anywhere, over.Rightmost || Rightmost);
    }

    // ---- parser.py AdapterSpecification ---------------------------------------------------------------------------------
    private sealed record ParsedSingle(string? Name, string? Restriction, string Sequence, SearchParams Parameters, AdapterOption Kind, bool Rightmost)
    {
        public AdapterType Type
        {
            get
            {
                bool anchored = Restriction == "anchored", noninternal = Restriction == "noninternal";
                if (Kind == AdapterOption.Anywhere)
                    return AdapterType.Anywhere;
                if (anchored)
                    return Kind == AdapterOption.Front ? AdapterType.AnchoredFront : AdapterType.AnchoredBack;
                if (noninternal)
                    return Kind == AdapterOption.Front ? AdapterType.NonInternalFront : AdapterType.NonInternalBack;
                return Kind == AdapterOption.Front ? AdapterType.Front : AdapterType.Back;
            }
        }
    }

    private static ParsedSingle ParseSingleSpecification(string spec, AdapterOption kind)
    {
        int semi = spec.IndexOf(';');
        string left = semi < 0 ? spec : spec[..semi];
        string parametersSpec = semi < 0 ? "" : spec[(semi + 1)..];
        string? name = null;
        int eq = left.IndexOf('=');
        if (eq >= 0)
        {
            name = left[..eq].Trim();
            left = left[(eq + 1)..];
        }

        left = left.Trim();
        var parameters = SearchParams.Parse(parametersSpec);
        left = ExpandBraces(left);
        bool rightmost = parameters.Rightmost;
        parameters = parameters with { Rightmost = false };

        // adapters consisting of only X characters are kept as they are (backwards compatibility)
        if (left.Trim('X').Length == 0)
            return new ParsedSingle(name, null, left, default, kind, false);

        string? frontRestriction = null, backRestriction = null;
        const string multiple = "You cannot use multiple placement restrictions for an adapter at the same time. Choose one of ^ADAPTER, ADAPTER$, XADAPTER or ADAPTERX";
        if (left.StartsWith('^')) { frontRestriction = "anchored"; left = left[1..]; }
        if (left.StartsWith('X') || left.StartsWith('x'))
        {
            if (frontRestriction is not null) throw new ArgumentException(multiple);
            frontRestriction = "noninternal"; left = left.TrimStart('x', 'X');
        }

        if (left.EndsWith('$')) { backRestriction = "anchored"; left = left[..^1]; }
        if (left.EndsWith('X') || left.EndsWith('x'))
        {
            if (backRestriction is not null) throw new ArgumentException(multiple);
            backRestriction = "noninternal"; left = left.TrimEnd('x', 'X');
        }

        if (frontRestriction is not null && backRestriction is not null)
            throw new ArgumentException(multiple);
        if (kind == AdapterOption.Front && backRestriction is not null)
            throw new ArgumentException("Allowed placement restrictions for a 5' adapter are XADAPTER and ^ADAPTER");
        if (kind == AdapterOption.Back && frontRestriction is not null)
            throw new ArgumentException("Allowed placement restrictions for a 3' adapter are ADAPTERX and ADAPTER$");
        string? restriction = frontRestriction ?? backRestriction;
        if (kind == AdapterOption.Anywhere && restriction is not null)
            throw new ArgumentException("Placement restrictions (with X, ^, $) not supported for 'anywhere' (-b) adapters");
        if (parameters.MinOverlap.HasValue && restriction == "anchored")
            throw new ArgumentException("Setting 'min_overlap=' (or 'o=') for anchored adapters is not possible because anchored adapters always need to match in full.");
        if (rightmost && (kind == AdapterOption.Anywhere || restriction is not null))
            throw new ArgumentException("'rightmost' only allowed with regular 5' and 3' adapters");
        if (parameters.MinOverlap > left.Length)
            parameters = parameters with { MinOverlap = left.Length };
        return new ParsedSingle(name, restriction, left, parameters, kind, rightmost);
    }

    // ---- parser.py make_adapter / _make_linked_adapter / _make_not_linked_adapter -----------------------------------------
    private static IAdapterSpec MakeAdapter(string spec, AdapterOption option, SearchParams searchParameters, string? name)
    {
        int ell = spec.IndexOf("...", StringComparison.Ordinal);
        string spec1 = ell < 0 ? spec : spec[..ell];
        string spec2 = ell < 0 ? "" : spec[(ell + 3)..];
        if (ell >= 0 && spec1.Length > 0 && spec2.Length > 0)
            return MakeLinkedAdapter(spec1, spec2, name, option, searchParameters);
        if (ell >= 0)
        {
            // _normalize_ellipsis
            if (option == AdapterOption.Anywhere)
                throw new ArgumentException("No ellipsis (\"...\") allowed in \"anywhere\" adapters");
            if (spec1.Length == 0)
            {
                if (option != AdapterOption.Back)
                    throw new ArgumentException("Invalid adapter specification");
                spec = spec2;
            }
            else
            {
                if (option == AdapterOption.Back)
                    option = AdapterOption.Front;
                spec = spec1;
            }
        }
        else
            spec = spec1;
        return MakeNotLinkedAdapter(spec, name, option, searchParameters);
    }

    private static LinkedAdapterSpec MakeLinkedAdapter(string spec1, string spec2, string? name, AdapterOption option, SearchParams searchParameters)
    {
        if (option == AdapterOption.Anywhere)
            throw new ArgumentException("'anywhere' (-b) adapters may not be linked");
        var front = ParseSingleSpecification(spec1, AdapterOption.Front);
        var back = ParseSingleSpecification(spec2, AdapterOption.Back);
        name ??= front.Name;
        bool frontAnchored = front.Restriction is not null, backAnchored = back.Restriction is not null;
        var frontParameters = searchParameters.Merge(front.Parameters);
        var backParameters = searchParameters.Merge(back.Parameters);
        bool frontRequired, backRequired;
        if (option == AdapterOption.Front) { frontRequired = true; backRequired = true; }
        else { frontRequired = frontAnchored; backRequired = backAnchored; }
        frontRequired = frontParameters.Required ?? frontRequired;
        backRequired = backParameters.Required ?? backRequired;
        // the remaining parameters are passed to the adapter constructors, which have no 'anywhere' keyword for linked parts
        if (frontParameters.Anywhere || backParameters.Anywhere)
            throw new ArgumentException("'anywhere' is not allowed within linked adapters");
        return new LinkedAdapterSpec(ToSpec(front, frontParameters, null), ToSpec(back, backParameters, null), frontRequired, backRequired, name);
    }

    private static AdapterSpec MakeNotLinkedAdapter(string spec, string? name, AdapterOption option, SearchParams searchParameters)
    {
        var parsed = ParseSingleSpecification(spec, option);
        if (parsed.Parameters.Required.HasValue)
            throw new ArgumentException("'required' and 'optional' can only be used within linked adapters");
        if (searchParameters.Required.HasValue)
            throw new ArgumentException("'required' and 'optional' can only be used within linked adapters");
        var merged = searchParameters.Merge(parsed.Parameters);
        // force_anywhere only reaches the regular 5'/3' adapters (others silently ignore it)
        bool forceAnywhere = parsed.Parameters.Anywhere && parsed.Type is AdapterType.Front or AdapterType.Back;
        return ToSpec(parsed, merged, name ?? parsed.Name) with { Anywhere = forceAnywhere };
    }

    private static AdapterSpec ToSpec(ParsedSingle p, SearchParams merged, string? name)
        => new(p.Sequence, p.Type, merged.MaxErrors, merged.MinOverlap, p.Rightmost, name ?? p.Name, merged.Indels, false);
}
