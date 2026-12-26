using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Alignment;

/// <summary><c>Bio.Nexus.Trees.NodeData</c>: the taxon, branch length, support (a float, or a string where Biopython keeps a taxonomy there) and special comment of one node.</summary>
public sealed class NexusNodeData
{
    /// <summary><c>data.taxon</c>.</summary>
    public string? Taxon { get; set; }

    /// <summary><c>data.branchlength</c> (a float; a string is possible only through the quirks of the parser).</summary>
    public object? BranchLength { get; set; } = 0.0;

    /// <summary><c>data.support</c> (null, a float or a string).</summary>
    public object? Support { get; set; }

    /// <summary><c>data.comment</c>: the special <c>[&amp;...]</c> comment.</summary>
    public string? Comment { get; set; }
}

/// <summary>A node of a <see cref="NexusTree"/> (<c>Bio.Nexus.Nodes.Node</c>).</summary>
public sealed class NexusNode
{
    /// <summary>The node id (its index in the tree).</summary>
    public int Id { get; internal set; }

    /// <summary>The id of the predecessor (null for the root).</summary>
    public int? Prev { get; internal set; }

    /// <summary>The ids of the successors.</summary>
    public List<int> Succ { get; } = [];

    /// <summary>The node data.</summary>
    public NexusNodeData Data { get; internal set; } = new();
}

/// <summary>
/// <c>Bio.Nexus.Trees.Tree</c> of Biopython 1.88 as the NEXUS reader needs it: the newick description of a <c>tree</c> command parsed into a chain of nodes (names, branch lengths, supports, <c>[&amp;...]</c> comments) with the quirks of the original
/// (a leaf-only description raises <c>IndexError</c>, <c>name:</c> without a value <c>TypeError</c>, ...), <see cref="GetTerminals"/>, <see cref="CountTerminals"/> and <see cref="ToNexusString"/> (<c>to_string</c>).
/// </summary>
public sealed class NexusTree
{
    private const string CommentStart = "[&";
    private const string CommentEnd = "]";
    private static readonly Regex BlockDelimiters = new(@"(\[&|\]|[(),])", RegexOptions.CultureInvariant);
    private readonly List<NexusNode> _nodes = [];

    /// <summary>Parses a tree description (<c>Tree(tree=text, ...)</c>).</summary>
    /// <exception cref="NexusTreeException">Unbalanced parentheses or an unterminated <c>[&amp;</c> comment.</exception>
    public NexusTree(string? tree = null, double weight = 1.0, bool rooted = false, string? name = "", bool valuesAreSupport = false)
    {
        Weight = weight;
        Rooted = rooted;
        Name = name;
        ValuesAreSupport = valuesAreSupport;
        var root = new NexusNode();
        Root = Add(root, null);
        if (!string.IsNullOrEmpty(tree))
        {
            tree = PythonText.Strip(tree).Replace("\n", "", StringComparison.Ordinal).Replace("\r", "", StringComparison.Ordinal).TrimEnd(';');
            var parsed = Parse(tree);
            root.Data = AddNodeData(root.Data, new Entry(new List<Parsed>(), parsed.Values));
            if (parsed.Subclades is null)
            {
                // Python iterates over the characters of the leaf text: a one-character item has no [1]
                if (parsed.Branch!.Length > 0)
                    throw new PythonIndexErrorException("string index out of range");
                return;
            }

            AddSubtree(root.Id, parsed.Subclades);
        }
    }

    /// <summary><c>tree.name</c>.</summary>
    public string? Name { get; }

    /// <summary><c>tree.weight</c>.</summary>
    public double Weight { get; }

    /// <summary><c>tree.rooted</c>.</summary>
    public bool Rooted { get; }

    /// <summary><c>tree.max_support</c>.</summary>
    public double MaxSupport { get; } = 1.0;

    /// <summary><c>tree.root</c>: the id of the root node.</summary>
    public int Root { get; }

    private bool ValuesAreSupport { get; }

    /// <summary><c>tree.all_ids()</c>.</summary>
    public IReadOnlyList<int> AllIds() => [.. _nodes.Select(n => n.Id)];

    /// <summary><c>tree.node(id)</c>.</summary>
    /// <exception cref="NexusTreeException">"Unknown node_id: 5".</exception>
    public NexusNode Node(int id) => id >= 0 && id < _nodes.Count ? _nodes[id] : throw new NexusTreeException($"Unknown node_id: {id}");

    /// <summary><c>tree.get_terminals()</c>: the ids of the nodes without successors.</summary>
    public List<int> GetTerminals() => [.. AllIds().Where(i => Node(i).Succ.Count == 0)];

    /// <summary><c>tree.count_terminals(node)</c>: the terminal nodes below the node (the node itself is not counted).</summary>
    public int CountTerminals(int? node = null) => Walk(node ?? Root).Count(n => Node(n).Succ.Count == 0);

    private IEnumerable<int> Walk(int node)
    {
        foreach (int n in Node(node).Succ)
        {
            yield return n;
            foreach (int m in Walk(n))
                yield return m;
        }
    }

    private int Add(NexusNode node, int? prev)
    {
        int id = _nodes.Count;
        node.Id = id;
        node.Prev = prev;
        if (prev is { } p)
            _nodes[p].Succ.Add(id);
        _nodes.Add(node);
        return id;
    }

    // ------------------------------------------------------------- parsing ----

    // A parsed (sub)tree: Subclades for an internal node, Branch for a leaf; Values is the list of floats / strings (null where Python has None)
    private sealed class Parsed
    {
        public string? Branch;
        public List<Parsed>? Subclades;
        public List<object?>? Values;
    }

    private sealed record Entry(object First, List<object?>? Values);

    private Parsed Parse(string tree)
    {
        tree = PythonText.Strip(tree);
        if (tree.Count(c => c == '(') != tree.Count(c => c == ')'))
            throw new NexusTreeException("Parentheses do not match in (sub)tree: " + tree);
        if (!tree.Contains('(', StringComparison.Ordinal))
        {
            int nodeComment = tree.IndexOf(CommentStart, StringComparison.Ordinal);
            int colon = tree.IndexOf(':', StringComparison.Ordinal);
            string branch;
            List<object?>? comment;
            if (colon == -1 && nodeComment == -1)
            {
                branch = tree;
                comment = [null];
            }
            else if (colon != -1 && (nodeComment == -1 || colon < nodeComment))
            {
                branch = tree[..colon];
                comment = GetValues(tree[(colon + 1)..]);
            }
            else
            {
                branch = tree[..nodeComment];
                comment = GetValues(tree[nodeComment..]);
            }

            return new Parsed { Branch = branch, Values = comment };
        }

        int closing = tree.LastIndexOf(')');
        var val = GetValues(tree[(closing + 1)..]);
        if (val is null || val.Count == 0)
            val = [null];
        var subtrees = new List<string>();
        int plevel = 0;
        int prev = 1;
        bool incomment = false;
        var blocks = SplitKeepingDelimiters(tree[1..closing]);
        for (int idx = 0; idx < blocks.Count; idx++)
        {
            string blk = blocks[idx];
            if (!incomment)
            {
                if (blk == "(")
                {
                    plevel++;
                }
                else if (blk == ")")
                {
                    plevel--;
                }
                else if (blk == CommentStart)
                {
                    incomment = true;
                }
                else if (blk == "," && plevel == 0)
                {
                    int p = blocks.Take(idx + 1).Sum(b => b.Length);
                    subtrees.Add(PySlice(tree, prev, p));
                    prev = p + 1;
                }
            }
            else if (blk == CommentEnd)
            {
                incomment = false;
            }
        }

        subtrees.Add(PySlice(tree, prev, closing));
        return new Parsed { Subclades = [.. subtrees.Select(Parse)], Values = val };
    }

    private static string PySlice(string s, int start, int end)
    {
        start = Math.Min(start, s.Length);
        end = Math.Min(end, s.Length);
        return end > start ? s[start..end] : "";
    }

    // re.split with a capturing group: the pieces between the delimiters and the delimiters themselves (empty pieces included)
    private static List<string> SplitKeepingDelimiters(string text)
    {
        var parts = new List<string>();
        int last = 0;
        foreach (Match m in BlockDelimiters.Matches(text))
        {
            parts.Add(text[last..m.Index]);
            parts.Add(m.Value);
            last = m.Index + m.Length;
        }

        parts.Add(text[last..]);
        return parts;
    }

    private static List<object?>? GetValues(string text)
    {
        if (text.Length == 0)
            return null;
        string? nodeComment = null;
        if (text.Contains(CommentStart, StringComparison.Ordinal))
        {
            int start = text.IndexOf(CommentStart, StringComparison.Ordinal);
            int end = text.IndexOf(CommentEnd, StringComparison.Ordinal);
            if (end == -1)
                throw new NexusTreeException($"Error in tree description: Found {CommentStart} without matching {CommentEnd}");
            nodeComment = text[start..(end + 1)];
            text = text[..start] + text[(end + 1)..];
        }

        var values = new List<object?>();
        string? taxonomy = null;
        foreach (string raw in text.Split(':'))
        {
            string part = PythonText.Strip(raw);
            if (part.Length == 0)
                continue;
            if (PythonText.TryParseFloat(part, out double d))
            {
                values.Add(d);
            }
            else
            {
                if (taxonomy is not null)
                    throw new InvalidOperationException("Two string taxonomies?");
                taxonomy = part;
            }
        }

        if (!string.IsNullOrEmpty(taxonomy))
            values.Insert(0, taxonomy);
        if (!string.IsNullOrEmpty(nodeComment))
            values.Add(nodeComment);
        return values;
    }

    private void AddSubtree(int parentId, List<Parsed> tree)
    {
        foreach (var st in tree)
        {
            var nd = new NexusNodeData();
            nd = AddNodeData(nd, new Entry(st.Subclades is null ? st.Branch! : st.Subclades, st.Values));
            var node = new NexusNode { Data = nd };
            if (st.Subclades is not null)
            {
                int sn = Add(node, parentId);
                AddSubtree(sn, st.Subclades);
            }
            else
            {
                nd.Taxon = st.Branch;
                Add(node, parentId);
            }
        }
    }

    // _add_nodedata: st[1] is the value list
    private NexusNodeData AddNodeData(NexusNodeData nd, Entry st)
    {
        var values = st.Values ?? throw new PythonTypeErrorException("'NoneType' object is not subscriptable");
        if (values.Count == 0)
            throw new PythonIndexErrorException("list index out of range");
        if (values[^1] is string last && last.StartsWith(CommentStart, StringComparison.Ordinal))
        {
            nd.Comment = last;
            values.RemoveAt(values.Count - 1);
        }
        else if (values[0] is string taxon)
        {
            nd.Taxon = taxon;
            values.RemoveAt(0);
        }

        if (values.Count >= 2)
        {
            nd.Support = values[0];
            if (values[1] is not null)
                nd.BranchLength = values[1];
        }
        else if (values.Count == 1)
        {
            if (!ValuesAreSupport)
            {
                if (values[0] is not null)
                    nd.BranchLength = values[0];
            }
            else
            {
                nd.Support = values[0];
            }
        }

        return nd;
    }

    // ------------------------------------------------------------- writing ----

    /// <summary><c>tree.to_string(...)</c>: the <c>tree name = ...;</c> line of a NEXUS trees block (or the bare newick text with <paramref name="plainNewick"/>).</summary>
    /// <param name="supportAsBranchLengths">Write the supports as branch lengths.</param>
    /// <param name="branchLengthsOnly">Write only the branch lengths.</param>
    /// <param name="plain">No supports / branch lengths (forced off by the two options above).</param>
    /// <param name="plainNewick">Return only the parenthesised text.</param>
    /// <param name="ladderize">"left", "LEFT", "right", "RIGHT" or null.</param>
    /// <param name="ignoreComments">Skip the node comments (the attribute <c>nodecomment</c> the parser never sets).</param>
    public string ToNexusString(bool supportAsBranchLengths = false, bool branchLengthsOnly = false, bool plain = true, bool plainNewick = false, string? ladderize = null, bool ignoreComments = true)
    {
        _ = ignoreComments;
        if (supportAsBranchLengths || branchLengthsOnly)
            plain = false;
        string Info(NexusNodeData data, bool terminal)
        {
            if (plain)
                return "";
            if (supportAsBranchLengths)
            {
                if (terminal)
                    return ":" + F2(MaxSupport);
                return Truthy(data.Support) ? ":" + F2(data.Support) : ":0.00";
            }

            if (branchLengthsOnly)
                return ":" + F5(data.BranchLength);
            if (terminal)
                return ":" + F5(data.BranchLength);
            if (data.BranchLength is not null && data.Support is not null)
                return F2(data.Support) + ":" + F5(data.BranchLength);
            if (data.BranchLength is not null)
                return "0.00000:" + F5(data.BranchLength);
            if (data.Support is not null)
                return F2(data.Support) + ":0.00000";
            return "0.00:0.00000";
        }

        List<int> Ladderize(List<int> nodes)
        {
            if (ladderize is "left" or "LEFT" or "right" or "RIGHT")
            {
                var sorted = nodes.Select(n => (Count: CountTerminals(n), Node: n)).OrderBy(x => x.Count).ThenBy(x => x.Node).ToList();
                if (ladderize is "right" or "RIGHT")
                    sorted.Reverse();
                return [.. sorted.Select(x => x.Node)];
            }

            return nodes;
        }

        string Newick(int node)
        {
            var n = Node(node);
            if (n.Succ.Count == 0)
            {
                if (n.Data.Taxon is null)
                    throw new PythonTypeErrorException("unsupported operand type(s) for +: 'NoneType' and 'str'");
                return n.Data.Taxon + Info(n.Data, true);
            }

            var subtrees = Ladderize(n.Succ).Select(Newick).ToList();
            return "(" + string.Join(',', subtrees) + ")" + Info(n.Data, false);
        }

        var line = new List<string> { "tree", string.IsNullOrEmpty(Name) ? "a_tree" : Name, "=" };
        if (Weight != 1)
            line.Add("[&W" + AlignmentCoordinateFormats.PyFloat(PythonText.Round3(Weight)) + "]");
        if (Rooted)
            line.Add("[&R]");
        var succ = Node(Root).Succ; // to_string calls ladderize_nodes(root.succ) without the argument: the first level is never ordered
        line.Add("(" + string.Join(',', succ.Select(Newick)) + ")");
        return plainNewick ? line[^1] : string.Join(' ', line) + ";";
    }

    /// <summary><c>str(tree)</c>: <c>to_string(plain=True)</c>.</summary>
    public override string ToString() => ToNexusString();

    private static bool Truthy(object? v) => v switch { null => false, double d => d != 0, string s => s.Length > 0, _ => true };

    private static string F2(object? v) => v switch
    {
        double d => FixedPoint(d, 2),
        _ => throw new ArgumentException("Unknown format code 'f' for object of type 'str'"),
    };

    private static string F5(object? v) => v switch
    {
        double d => FixedPoint(d, 5),
        _ => throw new ArgumentException("Unknown format code 'f' for object of type 'str'"),
    };

    // Python's f"{x:1.2f}"
    private static string FixedPoint(double d, int digits)
    {
        if (double.IsNaN(d))
            return "nan";
        if (double.IsInfinity(d))
            return d > 0 ? "inf" : "-inf";
        string r = d.ToString("F" + digits.ToString(CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
        return r;
    }
}
