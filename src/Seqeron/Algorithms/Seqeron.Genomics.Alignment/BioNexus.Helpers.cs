namespace Seqeron.Genomics.Alignment;

// NEXUS commands that are named like an attribute of the Biopython class: Nexus._parse_nexus_block does getattr(self, "_" + command)(options), so a command `get_indices` or `_init__` runs the internal helper
// (or the Python object protocol method) of that name with the options dictionary as its only argument. An AttributeError from inside is the "Unknown command" NexusError, any other exception escapes as it is.
public sealed partial class BioNexus
{
    // names of Nexus.__dict__ / object whose "call" with one dictionary argument ends in a TypeError of the interpreter: the text is the message of CPython 3.13
    private static readonly Dictionary<string, string> HelperTypeErrors = new(StringComparer.Ordinal)
    {
        ["_delattr__"] = "attribute name must be string, not 'dict'",
        ["_dict__"] = "'dict' object is not callable",
        ["_dir__"] = "Nexus.__dir__() takes no arguments (1 given)",
        ["_doc__"] = "'str' object is not callable",
        ["_firstlineno__"] = "'int' object is not callable",
        ["_format__"] = "__format__() argument must be str, not dict",
        ["_getattribute__"] = "attribute name must be string, not 'dict'",
        ["_getstate__"] = "Nexus.__getstate__() takes no arguments (1 given)",
        ["_hash__"] = "expected 0 arguments, got 1",
        ["_init_subclass__"] = "Nexus.__init_subclass__() takes no arguments (1 given)",
        ["_module__"] = "'str' object is not callable",
        ["_new__"] = "object.__new__(X): X is not a type object (dict)",
        ["_reduce__"] = "Nexus.__reduce__() takes no arguments (1 given)",
        ["_reduce_ex__"] = "'dict' object cannot be interpreted as an integer",
        ["_repr__"] = "expected 0 arguments, got 1",
        ["_setattr__"] = " expected 2 arguments, got 1",
        ["_sizeof__"] = "Nexus.__sizeof__() takes no arguments (1 given)",
        ["_static_attributes__"] = "'tuple' object is not callable",
        ["_str__"] = "expected 0 arguments, got 1",
        ["_weakref__"] = "'NoneType' object is not callable",
        ["apply_block_structure"] = "Nexus._apply_block_structure() missing 1 required positional argument: 'lines'",
        ["parse_list"] = "Nexus._parse_list() missing 1 required positional argument: 'set_type'",
        ["parse_nexus_block"] = "Nexus._parse_nexus_block() missing 1 required positional argument: 'contents'",
        ["unknown_nexus_block"] = "Nexus._unknown_nexus_block() missing 1 required positional argument: 'contents'",
    };

    // the helpers that return (a value the reader ignores): comparison operators (NotImplemented), __subclasshook__, the generator function _get_nexus_block (it is only created, never run)
    private static readonly HashSet<string> HelperNoOps = new(StringComparer.Ordinal)
    {
        "_eq__", "_ge__", "_gt__", "_le__", "_lt__", "_ne__", "_subclasshook__", "get_nexus_block",
    };

    /// <summary>The helper commands: true when <paramref name="command"/> names one of the attributes of the class (see the table above), false for an unknown command.</summary>
    private bool HelperCommand(string command, PyDict<string, string?> options)
    {
        if (HelperNoOps.Contains(command))
            return true;
        if (HelperTypeErrors.TryGetValue(command, out var message))
            throw new PythonTypeErrorException(message);
        switch (command)
        {
            case "_class__":
                // Nexus(options): an empty dictionary reads the default text, any other one is not a file, a handle or a string
                if (options.Count > 0)
                    throw new PythonKeyErrorException("slice(None, 100, None)");
                return true;
            case "_init__":
                if (options.Count > 0)
                    throw new PythonKeyErrorException("slice(None, 100, None)");
                ResetState();
                return true;
            case "adjust_charlabels":
                // _adjust_charlabels(exclude=options): .sort() of a dictionary
                if (options.Count > 0 && _charLabels is { Count: > 0 })
                    throw new PythonAttributeErrorException("'dict' object has no attribute 'sort'");
                return true;
            case "get_indices":
                GetIndicesOfOptions(options);
                return true;
            case "resolve":
                // _resolve(identifier=options): quotestrip({}) is None, any other dictionary has no startswith()
                if (options.Count > 0)
                    throw new PythonAttributeErrorException("'dict' object has no attribute 'startswith'");
                throw new NexusException("INTERNAL ERROR: Need type to resolve identifier.");
            case "check_taxlabels":
                throw new PythonAttributeErrorException("'dict' object has no attribute 'replace'");
            case "name_n_vector":
                throw new PythonAttributeErrorException("'dict' object has no attribute 'rest'");
            default:
                return false;
        }
    }

    // _get_indices(options): CharBuffer(options) is list(options), the keys of the dictionary
    private void GetIndicesOfOptions(PyDict<string, string?> options)
    {
        var opts = new NexusItemBuffer(options.Keys);
        string rest = opts.Rest();
        string? name = opts.NextWord();
        if (name == "*")
            name = opts.NextWord();
        if (string.IsNullOrEmpty(name))
            throw new NexusException($"Formatting error in line: {rest} ");
        if (opts.NextNonWhitespaceItem() != "=")
            throw new NexusException($"Formatting error in line: {rest} ");
        // the set type is the default of _get_indices (CHARSET)
        if (ParseList(opts, CharSet) is null)
            throw new NexusException($"Formatting error in line: {DictRepr(options)} ");
    }

    private static string DictRepr(PyDict<string, string?> options) =>
        "{" + string.Join(", ", options.Items.Select(kv => PythonText.ReprString(kv.Key) + ": " + (kv.Value is null ? "None" : PythonText.ReprString(kv.Value)))) + "}";

    /// <summary><c>Nexus.__init__(self, input)</c> run on the object (the helper command <c>_init__</c> with no options): every attribute is set back, then the default text is read.</summary>
    private void ResetState()
    {
        Ntax = 0;
        Nchar = 0;
        _unalteredTaxLabels = [];
        _taxLabels = [];
        _charLabels = null;
        _stateLabels = null;
        DataType = "dna";
        RespectCase = false;
        Missing = "?";
        Gap = "-";
        Symbols = null;
        Equate = null;
        MatchChar = null;
        Labels = null;
        Interleave = false;
        Tokens = false;
        _eliminate = null;
        _matrix = null;
        _unknownBlocks = [];
        _taxSets = new PyDict<string, List<string>>();
        _charSets = new PyDict<string, List<long>>();
        _charPartitions = new PyDict<string, PyDict<string, List<long>>>();
        _taxPartitions = new PyDict<string, PyDict<string, List<string>>>();
        _trees = [];
        _translate = null;
        _structured = [];
        _set = new PyDict<string, string?>();
        _options = new PyDict<string, string?>();
        CodonPosSet = null;
        _options["gapmode"] = "missing";
        Read(DefaultNexus, false);
    }
}
