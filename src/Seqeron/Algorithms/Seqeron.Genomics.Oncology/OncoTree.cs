using System.Text.Json;

namespace Seqeron.Genomics.Oncology;

/// <summary>Solid or liquid (haematological) form of a tumour type, as OncoKB derives it from the OncoTree tissue.</summary>
public enum TumorForm
{
    /// <summary>The form is not known (no tissue) or not unique.</summary>
    Unknown,

    /// <summary>Solid tumour.</summary>
    Solid,

    /// <summary>Liquid tumour: OncoTree tissue Lymph, Blood, Lymphoid or Myeloid.</summary>
    Liquid,

    /// <summary>A main type with both solid and liquid subtypes, or "All Tumors".</summary>
    Mixed
}

/// <summary>
/// One tumour type of an <see cref="OncoTree"/>: a coded OncoTree subtype, a main type (a group of subtypes without a
/// code), or one of the three groups "All Tumors", "All Solid Tumors" and "All Liquid Tumors".
/// Instances are created by the tree and compared by reference.
/// </summary>
public sealed class OncoTreeTumorType
{
    // The tissue level of OncoTree (1) is never reported as a parent tumour type.
    private const int FirstTumorLevel = 2;

    private readonly OncoTree _tree;
    private readonly List<OncoTreeTumorType> _children = new();

    internal OncoTreeTumorType(
        OncoTree tree, string? code, string? subtype, string mainType, string? tissue, int level, TumorForm form)
    {
        _tree = tree;
        Code = code;
        Subtype = subtype;
        MainType = mainType;
        Tissue = tissue;
        Level = level;
        Form = form;
    }

    /// <summary>OncoTree code (e.g. LUAD), or null for a main type or tumour group.</summary>
    public string? Code { get; }

    /// <summary>Subtype name (e.g. Lung Adenocarcinoma), or null for a main type or tumour group.</summary>
    public string? Subtype { get; }

    /// <summary>Main type name (e.g. Non-Small Cell Lung Cancer), or the name of the tumour group.</summary>
    public string MainType { get; }

    /// <summary>OncoTree tissue, or null for a main type or tumour group.</summary>
    public string? Tissue { get; }

    /// <summary>OncoTree level (1 = tissue); 0 for a main type, −1 for a tumour group.</summary>
    public int Level { get; }

    /// <summary>Solid, liquid or mixed form.</summary>
    public TumorForm Form { get; }

    /// <summary>Parent subtype, or null.</summary>
    public OncoTreeTumorType? Parent { get; private set; }

    /// <summary>Direct child subtypes.</summary>
    public IReadOnlyList<OncoTreeTumorType> Children => _children;

    /// <summary>Subtype name when present, otherwise the main type name.</summary>
    public string Name => Subtype ?? MainType;

    internal bool IsGroup => Level < 0;

    /// <summary>
    /// The tumour types to which evidence curated for this tumour type applies. A main type covers itself and all its
    /// subtypes; a subtype covers itself and its descendants, where a child counts only when its main type equals that
    /// of its own parent; "All Solid/Liquid Tumors" cover every type of that form and every mixed main type; "All
    /// Tumors" covers everything. Source: oncokb/oncokb <c>TumorTypeUtils.findEvidenceRelevantCancerTypes</c>.
    /// </summary>
    public IReadOnlySet<OncoTreeTumorType> CoveredTypes()
    {
        var covered = new HashSet<OncoTreeTumorType> { this };
        if (this == _tree.AllTumors)
        {
            covered.UnionWith(_tree.Subtypes);
            covered.UnionWith(_tree.MainTypes);
            covered.Add(_tree.AllSolidTumors);
            covered.Add(_tree.AllLiquidTumors);
        }
        else if (IsGroup)
        {
            covered.UnionWith(_tree.Subtypes.Concat(_tree.MainTypes).Where(t => t.Form == Form || t.Form == TumorForm.Mixed));
        }
        else if (Code is null)
        {
            covered.UnionWith(_tree.Subtypes.Where(t => t.MainType == MainType));
        }
        else
        {
            AddDescendants(this, covered);
        }

        return covered;
    }

    /// <summary>
    /// The tumour types that describe this one, most specific first: itself, its main type, its ancestors below the
    /// tissue level (each only when its main type equals that of its child), the solid or liquid tumour group, and
    /// "All Tumors". Source: oncokb/oncokb <c>TumorTypeUtils.findRelevantTumorTypes</c>, direction UPWARD.
    /// </summary>
    public IReadOnlyList<OncoTreeTumorType> BroaderTypes()
    {
        var types = new List<OncoTreeTumorType> { this };
        if (IsGroup)
        {
            if (this != _tree.AllTumors)
            {
                types.Add(_tree.AllTumors);
            }

            return types;
        }

        if (Code is not null && _tree.FindMainType(MainType) is { } mainType)
        {
            types.Add(mainType);
        }

        for (var type = this; type.Parent is { } parent && type.Level > FirstTumorLevel; type = parent)
        {
            if (parent.MainType == type.MainType)
            {
                types.Add(parent);
            }
        }

        bool solid = types.Exists(t => t.Form == TumorForm.Solid);
        bool liquid = types.Exists(t => t.Form == TumorForm.Liquid);
        if (solid)
        {
            types.Add(_tree.AllSolidTumors);
        }

        if (liquid)
        {
            types.Add(_tree.AllLiquidTumors);
        }

        types.Add(_tree.AllTumors);
        return types;
    }

    /// <summary>
    /// The form used to choose a propagation level for a tumour of this type: the single form of
    /// <see cref="BroaderTypes"/> without the tumour groups, otherwise the single solid or liquid group, otherwise
    /// <see cref="TumorForm.Unknown"/>. Source: oncokb/oncokb <c>TumorTypeUtils.checkTumorForm</c>.
    /// </summary>
    internal TumorForm QueryForm()
    {
        var broader = BroaderTypes();
        var form = SingleForm(broader.Where(t => !t.IsGroup).Select(t => t.Form));
        return form != TumorForm.Unknown
            ? form
            : SingleForm(broader.Where(t => t.IsGroup && t.Form != TumorForm.Mixed).Select(t => t.Form));
    }

    /// <summary>The form shared by all known forms, or <see cref="TumorForm.Unknown"/> when there is none or several.</summary>
    internal static TumorForm SingleForm(IEnumerable<TumorForm> forms)
    {
        var distinct = forms.Where(f => f != TumorForm.Unknown).Distinct().Take(2).ToList();
        return distinct.Count == 1 ? distinct[0] : TumorForm.Unknown;
    }

    internal void AttachTo(OncoTreeTumorType parent)
    {
        Parent = parent;
        parent._children.Add(this);
    }

    /// <inheritdoc />
    public override string ToString() => Code is null ? MainType : $"{Subtype} ({Code})";

    private static void AddDescendants(OncoTreeTumorType type, HashSet<OncoTreeTumorType> covered)
    {
        foreach (var child in type._children)
        {
            if (child.MainType == type.MainType)
            {
                covered.Add(child);
            }

            AddDescendants(child, covered);
        }
    }
}

/// <summary>
/// The OncoTree tumour-type classification (Kundra R et al. 2021, JCO Clin Cancer Inform 5:221–230) with the tumour-type
/// relations OncoKB uses to decide whether curated evidence applies to a tumour. The tree is not embedded: load a
/// version published by OncoTree (github.com/cBioPortal/oncotree, folder <c>trees</c>, CC BY 4.0).
/// </summary>
public sealed class OncoTree
{
    private static readonly HashSet<string> LiquidTissues = new(StringComparer.Ordinal)
    {
        "Lymph", "Blood", "Lymphoid", "Myeloid"
    };

    private const int GroupLevel = -1;

    private readonly Dictionary<string, OncoTreeTumorType> _byCode = new(StringComparer.OrdinalIgnoreCase);
    private readonly Dictionary<string, OncoTreeTumorType> _bySubtype = new(StringComparer.OrdinalIgnoreCase);
    private readonly Dictionary<string, OncoTreeTumorType> _byMainType = new(StringComparer.OrdinalIgnoreCase);
    private readonly List<OncoTreeTumorType> _subtypes = new();
    private readonly List<OncoTreeTumorType> _mainTypes = new();

    private OncoTree(IReadOnlyList<Node> nodes)
    {
        AllTumors = Group("All Tumors", TumorForm.Mixed);
        AllSolidTumors = Group("All Solid Tumors", TumorForm.Solid);
        AllLiquidTumors = Group("All Liquid Tumors", TumorForm.Liquid);

        foreach (var node in nodes)
        {
            var type = new OncoTreeTumorType(
                this, node.Code, node.Name, node.MainType ?? string.Empty, node.Tissue, node.Level, FormOf(node.Tissue));
            if (!_byCode.TryAdd(node.Code, type))
            {
                throw new FormatException($"OncoTree code '{node.Code}' occurs more than once.");
            }

            // Level 0 is the root node, which is not a tumour type.
            if (node.Level > 0)
            {
                _subtypes.Add(type);
                _bySubtype.TryAdd(node.Name, type);
            }
        }

        foreach (var node in nodes)
        {
            if (node.Parent is not null && _byCode.TryGetValue(node.Parent, out var parent))
            {
                _byCode[node.Code].AttachTo(parent);
            }
        }

        foreach (var group in _subtypes.Where(t => t.MainType.Length > 0).GroupBy(t => t.MainType, StringComparer.Ordinal))
        {
            var forms = group.Select(t => t.Form).Distinct().ToList();
            var mainType = new OncoTreeTumorType(
                this, code: null, subtype: null, group.Key, tissue: null, level: 0, forms.Count == 1 ? forms[0] : TumorForm.Mixed);
            _mainTypes.Add(mainType);
            _byMainType.TryAdd(group.Key, mainType);
        }
    }

    /// <summary>The group "All Tumors". Use it as the tumour type of a sample whose type is unknown.</summary>
    public OncoTreeTumorType AllTumors { get; }

    /// <summary>The group "All Solid Tumors".</summary>
    public OncoTreeTumorType AllSolidTumors { get; }

    /// <summary>The group "All Liquid Tumors".</summary>
    public OncoTreeTumorType AllLiquidTumors { get; }

    /// <summary>All coded tumour types, tissues included, in document order.</summary>
    public IReadOnlyList<OncoTreeTumorType> Subtypes => _subtypes;

    /// <summary>All main types.</summary>
    public IReadOnlyList<OncoTreeTumorType> MainTypes => _mainTypes;

    /// <summary>
    /// Reads an OncoTree version: the published nested document (<c>{"TISSUE":{"children":{…}}}</c>) or the flat array of
    /// the OncoTree API. Each node needs <c>code</c>, <c>name</c>, <c>mainType</c>, <c>tissue</c>, <c>parent</c> and <c>level</c>.
    /// </summary>
    /// <param name="json">The JSON document.</param>
    /// <exception cref="ArgumentNullException"><paramref name="json"/> is null.</exception>
    /// <exception cref="FormatException">The text is not JSON, a node is incomplete, or a code occurs twice.</exception>
    public static OncoTree Parse(string json)
    {
        ArgumentNullException.ThrowIfNull(json);
        try
        {
            using var document = JsonDocument.Parse(json);
            var nodes = new List<Node>();
            ReadChildren(document.RootElement, nodes);
            return new OncoTree(nodes);
        }
        catch (Exception e) when (e is JsonException or KeyNotFoundException or InvalidOperationException)
        {
            throw new FormatException("Not an OncoTree document: " + e.Message, e);
        }
    }

    /// <summary>
    /// Finds a tumour type by code, else subtype name, else main type name, else tumour group name, ignoring case.
    /// A few subtype names occur under several tissues (e.g. Dysgerminoma); the first one is returned, so prefer codes.
    /// </summary>
    /// <returns>The tumour type, or null when the name is unknown.</returns>
    public OncoTreeTumorType? FindByName(string name)
    {
        ArgumentNullException.ThrowIfNull(name);
        if ((_byCode.TryGetValue(name, out var type) && type.Level > 0) || _bySubtype.TryGetValue(name, out type)
            || _byMainType.TryGetValue(name, out type))
        {
            return type;
        }

        return new[] { AllTumors, AllSolidTumors, AllLiquidTumors }
            .FirstOrDefault(t => string.Equals(t.MainType, name, StringComparison.OrdinalIgnoreCase));
    }

    /// <summary>
    /// Finds a main type. Needed when a subtype has the same name (Non-Small Cell Lung Cancer, Melanoma):
    /// <see cref="FindByName"/> then returns the subtype.
    /// </summary>
    /// <returns>The main type, or null when the name is unknown.</returns>
    public OncoTreeTumorType? FindMainType(string mainType)
    {
        ArgumentNullException.ThrowIfNull(mainType);
        return _byMainType.GetValueOrDefault(mainType);
    }

    private OncoTreeTumorType Group(string name, TumorForm form) =>
        new(this, code: null, subtype: null, name, tissue: null, GroupLevel, form);

    private static TumorForm FormOf(string? tissue)
    {
        if (string.IsNullOrEmpty(tissue))
        {
            return TumorForm.Unknown;
        }

        return LiquidTissues.Contains(tissue) ? TumorForm.Liquid : TumorForm.Solid;
    }

    private static void ReadChildren(JsonElement container, List<Node> nodes)
    {
        var elements = container.ValueKind == JsonValueKind.Array
            ? container.EnumerateArray()
            : container.EnumerateObject().Select(p => p.Value);
        foreach (var element in elements)
        {
            nodes.Add(new Node(
                Required(element, "code"),
                Required(element, "name"),
                element.GetProperty("mainType").GetString(),
                element.GetProperty("tissue").GetString(),
                element.GetProperty("parent").GetString(),
                element.GetProperty("level").GetInt32()));
            if (element.TryGetProperty("children", out var children)
                && children.ValueKind is JsonValueKind.Array or JsonValueKind.Object)
            {
                ReadChildren(children, nodes);
            }
        }
    }

    private static string Required(JsonElement element, string property) =>
        element.GetProperty(property).GetString() ?? throw new FormatException($"OncoTree node without {property}.");

    private readonly record struct Node(string Code, string Name, string? MainType, string? Tissue, string? Parent, int Level);
}
