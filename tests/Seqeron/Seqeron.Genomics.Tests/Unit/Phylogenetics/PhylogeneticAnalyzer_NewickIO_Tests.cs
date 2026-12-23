namespace Seqeron.Genomics.Tests.Unit.Phylogenetics;

/// <summary>
/// Canonical tests for PHYLO-NEWICK-001: Newick I/O.
/// Tests ToNewick() and ParseNewick() methods in PhylogeneticAnalyzer.
/// 
/// Evidence: Wikipedia (Newick format), PHYLIP documentation (Felsenstein)
/// TestSpec: TestSpecs/PHYLO-NEWICK-001.md
/// Algorithm: docs/algorithms/Phylogenetics/Newick_Format.md
/// </summary>
[TestFixture]
[Category("PHYLO-NEWICK-001")]
[Description("Newick format parsing and export tests")]
public class PhylogeneticAnalyzer_NewickIO_Tests
{
    #region ToNewick Tests

    [Test]
    [Description("MUST: ToNewick output ends with semicolon (Wikipedia Grammar: Tree → Subtree ';')")]
    public void ToNewick_SimpleTree_EndsWithSemicolon()
    {
        // Arrange
        var sequences = new Dictionary<string, string>
        {
            ["A"] = "ACGT",
            ["B"] = "TCGT"
        };
        var tree = PhylogeneticAnalyzer.BuildTree(sequences);

        // Act
        string newick = PhylogeneticAnalyzer.ToNewick(tree.Root);

        // Assert
        Assert.That(newick, Does.EndWith(";"),
            "Newick format must end with semicolon (Wikipedia Grammar)");
    }

    [Test]
    [Description("MUST: ToNewick with branch lengths includes colons (Wikipedia: 'A:0.1,B:0.2')")]
    public void ToNewick_WithBranchLengths_IncludesColons()
    {
        // Arrange - known Newick input with exact branch lengths
        string input = "(A:0.1,B:0.2);";
        var tree = PhylogeneticAnalyzer.ParseNewick(input);

        // Act
        string newick = PhylogeneticAnalyzer.ToNewick(tree, includeBranchLengths: true);

        // Assert - verify Name:number format per Wikipedia grammar (Length → ":" number)
        Assert.Multiple(() =>
        {
            Assert.That(newick, Does.Contain(":"),
                "Branch lengths use colon notation (Wikipedia Examples)");
            Assert.That(newick, Does.Match(@"A:\d+\.\d+"),
                "Leaf A must have Name:number format");
            Assert.That(newick, Does.Match(@"B:\d+\.\d+"),
                "Leaf B must have Name:number format");
        });
    }

    [Test]
    [Description("MUST: ToNewick without branch lengths has no colons")]
    public void ToNewick_WithoutBranchLengths_NoColons()
    {
        // Arrange
        var sequences = new Dictionary<string, string>
        {
            ["A"] = "ACGT",
            ["B"] = "TCGT"
        };
        var tree = PhylogeneticAnalyzer.BuildTree(sequences);

        // Act
        string newick = PhylogeneticAnalyzer.ToNewick(tree.Root, includeBranchLengths: false);

        // Assert
        Assert.That(newick, Does.Not.Contain(":"),
            "Without branch lengths, no colons should appear");
    }

    [Test]
    [Description("MUST: ToNewick output contains all leaf names")]
    public void ToNewick_ContainsAllLeafNames()
    {
        // Arrange
        var sequences = new Dictionary<string, string>
        {
            ["Human"] = "ACGTACGT",
            ["Chimp"] = "ACGTACGA",
            ["Mouse"] = "TCGTACGT",
            ["Rat"] = "TCGTACGA"
        };
        var tree = PhylogeneticAnalyzer.BuildTree(sequences);

        // Act
        string newick = PhylogeneticAnalyzer.ToNewick(tree.Root);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(newick, Does.Contain("Human"), "Must contain 'Human'");
            Assert.That(newick, Does.Contain("Chimp"), "Must contain 'Chimp'");
            Assert.That(newick, Does.Contain("Mouse"), "Must contain 'Mouse'");
            Assert.That(newick, Does.Contain("Rat"), "Must contain 'Rat'");
        });
    }

    [Test]
    [Description("MUST: ToNewick on null node returns empty string")]
    public void ToNewick_NullNode_ReturnsEmptyString()
    {
        // Act
        string newick = PhylogeneticAnalyzer.ToNewick(null!);

        // Assert
        Assert.That(newick, Is.Empty,
            "ToNewick(null) should return empty string");
    }

    [Test]
    [Description("SHOULD: ToNewick handles large trees correctly")]
    public void ToNewick_LargeTree_ProducesValidFormat()
    {
        // Arrange - 8 taxa
        var sequences = new Dictionary<string, string>
        {
            ["Taxon1"] = "ACGTACGTACGT",
            ["Taxon2"] = "ACGTACGTACGA",
            ["Taxon3"] = "ACGTACGTACGC",
            ["Taxon4"] = "TCGTACGTACGT",
            ["Taxon5"] = "TCGTACGTACGA",
            ["Taxon6"] = "GCGTACGTACGT",
            ["Taxon7"] = "GCGTACGTACGA",
            ["Taxon8"] = "CCGTACGTACGT"
        };
        var tree = PhylogeneticAnalyzer.BuildTree(sequences);

        // Act
        string newick = PhylogeneticAnalyzer.ToNewick(tree.Root);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(newick, Does.EndWith(";"), "Must end with semicolon");
            Assert.That(newick.Count(c => c == '('), Is.EqualTo(newick.Count(c => c == ')')),
                "Parentheses must be balanced");
            for (int i = 1; i <= 8; i++)
            {
                Assert.That(newick, Does.Contain($"Taxon{i}"), $"Must contain Taxon{i}");
            }
        });
    }

    #endregion

    #region ParseNewick Tests

    [Test]
    [Description("MUST: ParseNewick parses simple binary tree (Wikipedia: '(A,B);')")]
    public void ParseNewick_SimpleBinaryTree_ParsesCorrectly()
    {
        // Arrange - Wikipedia example
        string newick = "(A,B);";

        // Act
        var node = PhylogeneticAnalyzer.ParseNewick(newick);

        // Assert - verify structure AND leaf names per Wikipedia grammar
        Assert.Multiple(() =>
        {
            Assert.That(node, Is.Not.Null, "Root should not be null");
            Assert.That(node.IsLeaf, Is.False, "Root should be internal node");
            Assert.That(node.Left, Is.Not.Null, "Left child should exist");
            Assert.That(node.Right, Is.Not.Null, "Right child should exist");
            Assert.That(node.Left!.IsLeaf, Is.True, "Left should be leaf");
            Assert.That(node.Right!.IsLeaf, Is.True, "Right should be leaf");
            Assert.That(node.Left!.Name, Is.EqualTo("A"), "Left leaf name should be 'A'");
            Assert.That(node.Right!.Name, Is.EqualTo("B"), "Right leaf name should be 'B'");
        });
    }

    [Test]
    [Description("MUST: ParseNewick extracts branch lengths (Wikipedia: '(A:0.1,B:0.2);')")]
    public void ParseNewick_WithBranchLengths_ExtractsValues()
    {
        // Arrange - Wikipedia popular format example
        string newick = "(A:0.1,B:0.2);";

        // Act
        var node = PhylogeneticAnalyzer.ParseNewick(newick);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(node.Left!.BranchLength, Is.EqualTo(0.1).Within(0.0001),
                "Left branch length should be 0.1");
            Assert.That(node.Right!.BranchLength, Is.EqualTo(0.2).Within(0.0001),
                "Right branch length should be 0.2");
            Assert.That(node.Left.Name, Is.EqualTo("A"), "Left name should be A");
            Assert.That(node.Right.Name, Is.EqualTo("B"), "Right name should be B");
        });
    }

    [Test]
    [Description("MUST: ParseNewick handles nested trees (Wikipedia: '((A,B),(C,D));')")]
    public void ParseNewick_NestedBinaryTree_ParsesRecursively()
    {
        // Arrange - Wikipedia example
        string newick = "((A,B),(C,D));";

        // Act
        var node = PhylogeneticAnalyzer.ParseNewick(newick);

        // Assert - verify full tree structure per Wikipedia grammar
        Assert.Multiple(() =>
        {
            Assert.That(node.IsLeaf, Is.False, "Root should be internal");
            Assert.That(node.Left!.IsLeaf, Is.False, "Left subtree should be internal");
            Assert.That(node.Right!.IsLeaf, Is.False, "Right subtree should be internal");

            // Left subtree: (A,B)
            Assert.That(node.Left!.Left!.Name, Is.EqualTo("A"), "Left-Left should be 'A'");
            Assert.That(node.Left!.Right!.Name, Is.EqualTo("B"), "Left-Right should be 'B'");

            // Right subtree: (C,D)
            Assert.That(node.Right!.Left!.Name, Is.EqualTo("C"), "Right-Left should be 'C'");
            Assert.That(node.Right!.Right!.Name, Is.EqualTo("D"), "Right-Right should be 'D'");
        });

        var leaves = PhylogeneticAnalyzer.GetLeaves(node).Select(l => l.Name).OrderBy(n => n).ToList();
        Assert.That(leaves, Is.EquivalentTo(new[] { "A", "B", "C", "D" }), "Should have exactly leaves A, B, C, D");
    }

    [Test]
    [Description("MUST: ParseNewick preserves leaf count")]
    public void ParseNewick_LeafCountMatchesInput()
    {
        // Arrange - test various sizes
        var testCases = new[]
        {
            ("(A,B);", 2),
            ("((A,B),C);", 3),
            ("((A,B),(C,D));", 4),
            ("(((A,B),C),(D,E));", 5)
        };

        foreach (var (newick, expectedCount) in testCases)
        {
            // Act
            var node = PhylogeneticAnalyzer.ParseNewick(newick);
            var leaves = PhylogeneticAnalyzer.GetLeaves(node).ToList();

            // Assert
            Assert.That(leaves, Has.Count.EqualTo(expectedCount),
                $"Tree '{newick}' should have {expectedCount} leaves");
        }
    }

    [Test]
    [Description("SHOULD: ParseNewick extracts internal node names")]
    public void ParseNewick_InternalNodeNames_ExtractsName()
    {
        // Arrange - simple binary tree with internal node name
        string newick = "(A,B)Root;";

        // Act
        var node = PhylogeneticAnalyzer.ParseNewick(newick);

        // Assert
        Assert.That(node.Name, Is.EqualTo("Root"),
            "Internal node name should be 'Root'");
    }

    [Test]
    [Description("SHOULD: ParseNewick handles binary tree with all features")]
    public void ParseNewick_FullFormat_ParsesAllFields()
    {
        // Arrange - Binary tree with names and branch lengths (Wikipedia full format)
        // Note: Implementation supports binary trees only
        string newick = "((A:0.1,B:0.2)AB:0.3,(C:0.4,D:0.5)CD:0.6)Root;";

        // Act
        var node = PhylogeneticAnalyzer.ParseNewick(newick);

        // Assert - verify ALL fields: names AND branch lengths
        Assert.Multiple(() =>
        {
            // Node names
            Assert.That(node.Name, Is.EqualTo("Root"), "Root name should be 'Root'");
            Assert.That(node.Left!.Name, Is.EqualTo("AB"), "Left subtree should be 'AB'");
            Assert.That(node.Right!.Name, Is.EqualTo("CD"), "Right subtree should be 'CD'");

            // Branch lengths for internal nodes
            Assert.That(node.Left!.BranchLength, Is.EqualTo(0.3).Within(0.0001),
                "AB branch length should be 0.3");
            Assert.That(node.Right!.BranchLength, Is.EqualTo(0.6).Within(0.0001),
                "CD branch length should be 0.6");

            // Leaf names
            Assert.That(node.Left!.Left!.Name, Is.EqualTo("A"), "Left-Left should be 'A'");
            Assert.That(node.Left!.Right!.Name, Is.EqualTo("B"), "Left-Right should be 'B'");
            Assert.That(node.Right!.Left!.Name, Is.EqualTo("C"), "Right-Left should be 'C'");
            Assert.That(node.Right!.Right!.Name, Is.EqualTo("D"), "Right-Right should be 'D'");

            // Leaf branch lengths
            Assert.That(node.Left!.Left!.BranchLength, Is.EqualTo(0.1).Within(0.0001),
                "A branch length should be 0.1");
            Assert.That(node.Left!.Right!.BranchLength, Is.EqualTo(0.2).Within(0.0001),
                "B branch length should be 0.2");
            Assert.That(node.Right!.Left!.BranchLength, Is.EqualTo(0.4).Within(0.0001),
                "C branch length should be 0.4");
            Assert.That(node.Right!.Right!.BranchLength, Is.EqualTo(0.5).Within(0.0001),
                "D branch length should be 0.5");
        });

        var leaves = PhylogeneticAnalyzer.GetLeaves(node).Select(l => l.Name).OrderBy(n => n).ToList();
        Assert.That(leaves, Is.EquivalentTo(new[] { "A", "B", "C", "D" }),
            "Should contain all four leaf names");
    }

    [Test]
    [Description("COULD: ParseNewick handles single taxon (PHYLIP: 'A;')")]
    public void ParseNewick_SingleTaxon_ParsesSingleNode()
    {
        // Arrange - PHYLIP example
        string newick = "A;";

        // Act
        var node = PhylogeneticAnalyzer.ParseNewick(newick);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(node, Is.Not.Null, "Node should not be null");
            Assert.That(node.Name, Is.EqualTo("A"), "Name should be A");
            Assert.That(node.IsLeaf, Is.True, "Single taxon is a leaf");
        });
    }

    [Test]
    [Description("MUST: ParseNewick handles root branch length (Olsen: tree ==> descendant_list [root_label] [:branch_length] ;)")]
    public void ParseNewick_RootBranchLength_ExtractsValue()
    {
        // Arrange - Olsen grammar: tree ==> descendant_list [root_label] [:branch_length] ;
        // TreeAlign convention: root node with branch length 0.0
        // Source: Olsen (1990), also PHYLIP notes (TreeAlign writes root branch length)
        string newick = "(A:0.1,B:0.2):0.0;";

        // Act
        var node = PhylogeneticAnalyzer.ParseNewick(newick);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(node.BranchLength, Is.EqualTo(0.0).Within(0.0001),
                "Root branch length should be 0.0");
            Assert.That(node.Left!.BranchLength, Is.EqualTo(0.1).Within(0.0001),
                "Left branch length should be 0.1");
            Assert.That(node.Right!.BranchLength, Is.EqualTo(0.2).Within(0.0001),
                "Right branch length should be 0.2");
        });
    }

    [Test]
    [Description("MUST: ParseNewick handles root with name and branch length (Olsen grammar)")]
    public void ParseNewick_RootNameAndBranchLength_ParsesCorrectly()
    {
        // Arrange - Wikipedia example: '(:0.1,:0.2,(:0.3,:0.4):0.5):0.0;' (all have distance to parent)
        // Adapted for binary: root with name and branch length
        string newick = "(A:0.1,B:0.2)Root:0.5;";

        // Act
        var node = PhylogeneticAnalyzer.ParseNewick(newick);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(node.Name, Is.EqualTo("Root"), "Root name should be 'Root'");
            Assert.That(node.BranchLength, Is.EqualTo(0.5).Within(0.0001),
                "Root branch length should be 0.5");
        });
    }

    #endregion

    #region Round-Trip Tests

    [Test]
    [Description("MUST: Round-trip preserves all leaf names")]
    public void RoundTrip_PreservesLeafNames()
    {
        // Arrange
        var sequences = new Dictionary<string, string>
        {
            ["Human"] = "ACGTACGT",
            ["Chimp"] = "ACGTACGA",
            ["Gorilla"] = "ACGTACGC",
            ["Mouse"] = "TCGTACGT"
        };
        var tree = PhylogeneticAnalyzer.BuildTree(sequences);

        // Act
        string newick = PhylogeneticAnalyzer.ToNewick(tree.Root);
        var parsed = PhylogeneticAnalyzer.ParseNewick(newick);

        // Assert
        var originalLeaves = PhylogeneticAnalyzer.GetLeaves(tree.Root)
            .Select(l => l.Name).OrderBy(n => n).ToList();
        var parsedLeaves = PhylogeneticAnalyzer.GetLeaves(parsed)
            .Select(l => l.Name).OrderBy(n => n).ToList();

        Assert.That(parsedLeaves, Is.EquivalentTo(originalLeaves),
            "Round-trip must preserve all leaf names");
    }

    [Test]
    [Description("MUST: Round-trip preserves tree topology (sibling relationships)")]
    public void RoundTrip_PreservesTopology()
    {
        // Arrange - known topology: (A,B) siblings, (C,D) siblings
        // Use known Newick to avoid coupling with UPGMA implementation
        string input = "((A:0.1,B:0.2):0.3,(C:0.4,D:0.5):0.6);";
        var tree = PhylogeneticAnalyzer.ParseNewick(input);

        // Act - round-trip: ToNewick → ParseNewick
        string newick = PhylogeneticAnalyzer.ToNewick(tree, includeBranchLengths: true);
        var parsed = PhylogeneticAnalyzer.ParseNewick(newick);

        // Assert - verify actual topology, not just leaf count
        var leftLeaves = PhylogeneticAnalyzer.GetLeaves(parsed.Left!)
            .Select(l => l.Name).OrderBy(n => n).ToList();
        var rightLeaves = PhylogeneticAnalyzer.GetLeaves(parsed.Right!)
            .Select(l => l.Name).OrderBy(n => n).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(parsed.IsLeaf, Is.False, "Root should be internal");
            Assert.That(leftLeaves, Is.EquivalentTo(new[] { "A", "B" }),
                "Left subtree must contain siblings A and B");
            Assert.That(rightLeaves, Is.EquivalentTo(new[] { "C", "D" }),
                "Right subtree must contain siblings C and D");
        });
    }

    [Test]
    [Description("SHOULD: Round-trip preserves branch lengths with tolerance")]
    public void RoundTrip_PreservesBranchLengths()
    {
        // Arrange - known Newick with exact branch lengths (not BuildTree)
        // Tests round-trip fidelity independent of UPGMA implementation
        string input = "((A:0.1,B:0.2):0.3,(C:0.4,D:0.5):0.6);";
        var tree = PhylogeneticAnalyzer.ParseNewick(input);

        // Act - round-trip: ToNewick → ParseNewick
        string newick = PhylogeneticAnalyzer.ToNewick(tree, includeBranchLengths: true);
        var parsed = PhylogeneticAnalyzer.ParseNewick(newick);

        // Assert - verify INDIVIDUAL branch lengths, not just total
        // Tolerance = ±0.0001 (F4 format precision: ±0.00005 per round-trip)
        Assert.Multiple(() =>
        {
            Assert.That(parsed.Left!.Left!.BranchLength, Is.EqualTo(0.1).Within(0.0001),
                "A branch length should survive round-trip");
            Assert.That(parsed.Left!.Right!.BranchLength, Is.EqualTo(0.2).Within(0.0001),
                "B branch length should survive round-trip");
            Assert.That(parsed.Left!.BranchLength, Is.EqualTo(0.3).Within(0.0001),
                "Left subtree branch length should survive round-trip");
            Assert.That(parsed.Right!.Left!.BranchLength, Is.EqualTo(0.4).Within(0.0001),
                "C branch length should survive round-trip");
            Assert.That(parsed.Right!.Right!.BranchLength, Is.EqualTo(0.5).Within(0.0001),
                "D branch length should survive round-trip");
            Assert.That(parsed.Right!.BranchLength, Is.EqualTo(0.6).Within(0.0001),
                "Right subtree branch length should survive round-trip");
        });
    }

    [Test]
    [Description("MUST: Round-trip preserves internal node names (Wikipedia grammar: Internal → '(' BranchSet ')' Name)")]
    public void RoundTrip_FullFormat_PreservesInternalNames()
    {
        // Arrange - Wikipedia full format adapted to binary tree:
        // Original Wikipedia: (A:0.1,B:0.2,(C:0.3,D:0.4)E:0.5)F; (trifurcating)
        // Binary equivalent with all features: names + branch lengths on all nodes
        string input = "((A:0.1,B:0.2)AB:0.3,(C:0.4,D:0.5)CD:0.6)Root;";

        // Act
        var parsed = PhylogeneticAnalyzer.ParseNewick(input);
        string output = PhylogeneticAnalyzer.ToNewick(parsed, includeBranchLengths: true);
        var reparsed = PhylogeneticAnalyzer.ParseNewick(output);

        // Assert - Internal node names must survive round-trip
        Assert.Multiple(() =>
        {
            Assert.That(reparsed.Name, Is.EqualTo("Root"),
                "Root name must be preserved in round-trip");
            Assert.That(reparsed.Left!.Name, Is.EqualTo("AB"),
                "Left subtree name must be preserved in round-trip");
            Assert.That(reparsed.Right!.Name, Is.EqualTo("CD"),
                "Right subtree name must be preserved in round-trip");
        });

        // Also verify leaf names
        var leaves = PhylogeneticAnalyzer.GetLeaves(reparsed).Select(l => l.Name).OrderBy(n => n).ToList();
        Assert.That(leaves, Is.EquivalentTo(new[] { "A", "B", "C", "D" }),
            "Leaf names must be preserved in round-trip");
    }

    [Test]
    [Description("MUST: ToNewick emits internal node names for valid labels (Wikipedia grammar)")]
    public void ToNewick_WithValidInternalNames_EmitsNames()
    {
        // Arrange - Build a tree with valid internal node names (not UPGMA auto-generated)
        string input = "((A:0.1,B:0.2)AB:0.3,(C:0.4,D:0.5)CD:0.6)Root;";
        var tree = PhylogeneticAnalyzer.ParseNewick(input);

        // Act
        string newick = PhylogeneticAnalyzer.ToNewick(tree, includeBranchLengths: true);

        // Assert - Internal node names should appear in output
        Assert.Multiple(() =>
        {
            Assert.That(newick, Does.Contain(")AB:"),
                "Output must contain internal name 'AB' after closing paren");
            Assert.That(newick, Does.Contain(")CD:"),
                "Output must contain internal name 'CD' after closing paren");
            Assert.That(newick, Does.EndWith("Root;"),
                "Output must end with root name 'Root' before semicolon");
        });
    }

    [Test]
    [Description("MUST: ToNewick omits invalid internal node names (Olsen: unquoted labels prohibit metacharacters)")]
    public void ToNewick_WithMetacharacterNames_OmitsInvalidNames()
    {
        // Arrange - UPGMA/NJ generates names like '(Human,Chimp)' containing Newick metacharacters.
        // Per Olsen spec, unquoted labels may not contain parentheses, commas, etc.
        var sequences = new Dictionary<string, string>
        {
            ["Human"] = "ACGTACGT",
            ["Chimp"] = "TCGTACGT"
        };
        var tree = PhylogeneticAnalyzer.BuildTree(sequences);

        // Act
        string newick = PhylogeneticAnalyzer.ToNewick(tree.Root, includeBranchLengths: true);

        // Assert - Auto-generated names with metacharacters should NOT appear as labels
        // The output should have ')' immediately followed by ':' or ';', not by a name containing '('
        Assert.That(newick, Does.Not.Match(@"\)[^:;,)]+\("),
            "Invalid metacharacter names must not appear in output");
        // But leaf names should still be present
        Assert.Multiple(() =>
        {
            Assert.That(newick, Does.Contain("Human"), "Leaf name 'Human' must be present");
            Assert.That(newick, Does.Contain("Chimp"), "Leaf name 'Chimp' must be present");
        });
    }

    #endregion

    #region Edge Cases

    [Test]
    [Description("MUST: ParseNewick throws on empty string")]
    public void ParseNewick_EmptyString_ThrowsArgumentException()
    {
        // Act & Assert
        var ex = Assert.Throws<ArgumentException>(() =>
            PhylogeneticAnalyzer.ParseNewick(""));

        Assert.That(ex!.Message, Does.Contain("empty").IgnoreCase,
            "Exception message should indicate empty input");
    }

    [Test]
    [Description("MUST: ParseNewick throws on null string")]
    public void ParseNewick_NullString_ThrowsArgumentException()
    {
        // Act & Assert
        Assert.Throws<ArgumentException>(() =>
            PhylogeneticAnalyzer.ParseNewick(null!));
    }

    [Test]
    [Description("SHOULD: ParseNewick handles whitespace-only as empty")]
    public void ParseNewick_WhitespaceOnly_ThrowsArgumentException()
    {
        // Act & Assert
        Assert.Throws<ArgumentException>(() =>
            PhylogeneticAnalyzer.ParseNewick("   "));
    }

    [Test]
    [Description("SHOULD: ParseNewick handles trailing whitespace gracefully")]
    public void ParseNewick_TrailingWhitespace_ParsesCorrectly()
    {
        // Arrange
        string newick = "(A,B);  ";

        // Act
        var node = PhylogeneticAnalyzer.ParseNewick(newick);

        // Assert
        Assert.That(node, Is.Not.Null);
        Assert.That(PhylogeneticAnalyzer.GetLeaves(node).Count(), Is.EqualTo(2));
    }

    [Test]
    [Description("SHOULD: ParseNewick handles missing semicolon gracefully (Wikipedia grammar requires ';' but parser is lenient)")]
    public void ParseNewick_MissingSemicolon_ParsesCorrectly()
    {
        // Arrange - Wikipedia grammar: Tree → Subtree ";". Semicolon is required.
        // However, parser is lenient: it strips trailing ';' if present and parses regardless.
        // Source: Wikipedia Newick format § Grammar rules.
        string newick = "(A,B)";

        // Act
        var node = PhylogeneticAnalyzer.ParseNewick(newick);

        // Assert - verify full parse result, not just non-null
        Assert.Multiple(() =>
        {
            Assert.That(node, Is.Not.Null, "Root should not be null");
            Assert.That(node.IsLeaf, Is.False, "Root should be internal");
            Assert.That(node.Left!.Name, Is.EqualTo("A"), "Left leaf should be 'A'");
            Assert.That(node.Right!.Name, Is.EqualTo("B"), "Right leaf should be 'B'");
        });
    }

    #endregion

    #region Multifurcation (N-ary) support — PHYLO-NEWICK-001 (C2): parse + write genuine polytomies

    [Test]
    [Description("MUST: ParseNewick parses a multifurcating (3-child) root '(A,B,C);' into a node with exactly 3 children (polytomy), not a truncated/binary node.")]
    public void ParseNewick_MultifurcatingRoot_ParsesThreeChildren()
    {
        // Newick grammar: BranchSet → Branch ("," Branch)* — a node with ≥3 children is a
        // genuine multifurcation/polytomy (Wikipedia "Newick format"). Hand-derived: the root
        // of "(A,B,C);" has 3 leaf children named A, B, C, in input order.
        var root = PhylogeneticAnalyzer.ParseNewick("(A,B,C);");

        Assert.Multiple(() =>
        {
            Assert.That(root.IsLeaf, Is.False, "Root with 3 children is internal");
            Assert.That(root.Children.Count, Is.EqualTo(3), "Root must have exactly 3 children (polytomy)");
            Assert.That(root.Children[0].Name, Is.EqualTo("A"));
            Assert.That(root.Children[1].Name, Is.EqualTo("B"));
            Assert.That(root.Children[2].Name, Is.EqualTo("C"));
            Assert.That(root.Children.All(c => c.IsLeaf), Is.True, "All three children are leaves");
            Assert.That(PhylogeneticAnalyzer.GetLeaves(root).Select(l => l.Name),
                Is.EqualTo(new[] { "A", "B", "C" }), "Leaves in input order");
        });
    }

    [Test]
    [Description("MUST: '(A,B,C);' round-trips identically through ToNewick (no branch lengths) — write of a 3-child node yields '(A,B,C);'.")]
    public void ParseNewick_MultifurcatingRoot_RoundTripsIdentically()
    {
        // Hand-derived: a 3-leaf polytomy with no branch lengths serialises to "(A,B,C);"
        // exactly (open paren, comma-separated children in order, close paren, ';').
        var root = PhylogeneticAnalyzer.ParseNewick("(A,B,C);");

        string written = PhylogeneticAnalyzer.ToNewick(root, includeBranchLengths: false);

        Assert.That(written, Is.EqualTo("(A,B,C);"),
            "A 3-child polytomy must write back byte-for-byte as '(A,B,C);'");

        // And re-parsing the written form yields the same 3-child shape.
        var reparsed = PhylogeneticAnalyzer.ParseNewick(written);
        Assert.That(reparsed.Children.Count, Is.EqualTo(3));
    }

    [Test]
    [Description("MUST: ParseNewick parses a multifurcating nested subtree '(A,B,(C,D,E));' — outer node has 3 children, the third being a 3-child polytomy.")]
    public void ParseNewick_MultifurcatingNestedSubtree_ParsesNestedPolytomy()
    {
        // Hand-derived from the grammar: outer BranchSet = A, B, (C,D,E). The third child is
        // itself an internal node with 3 leaf children C, D, E. Total 5 leaves.
        var root = PhylogeneticAnalyzer.ParseNewick("(A,B,(C,D,E));");

        Assert.Multiple(() =>
        {
            Assert.That(root.Children.Count, Is.EqualTo(3), "Outer node has 3 children");
            Assert.That(root.Children[0].Name, Is.EqualTo("A"));
            Assert.That(root.Children[1].Name, Is.EqualTo("B"));
            Assert.That(root.Children[2].IsLeaf, Is.False, "Third child is the nested polytomy");
            Assert.That(root.Children[2].Children.Count, Is.EqualTo(3), "Nested polytomy has 3 children");
            Assert.That(root.Children[2].Children.Select(c => c.Name),
                Is.EqualTo(new[] { "C", "D", "E" }));
            Assert.That(PhylogeneticAnalyzer.GetLeaves(root).Count(), Is.EqualTo(5));
        });

        // Round-trip preserves the nested polytomy exactly.
        string written = PhylogeneticAnalyzer.ToNewick(root, includeBranchLengths: false);
        Assert.That(written, Is.EqualTo("(A,B,(C,D,E));"));
    }

    [Test]
    [Description("MUST: multifurcation with branch lengths '(A:0.1,B:0.2,C:0.3);' parses to 3 children with the exact per-child branch lengths and round-trips.")]
    public void ParseNewick_MultifurcationWithBranchLengths_PreservesLengths()
    {
        var root = PhylogeneticAnalyzer.ParseNewick("(A:0.1,B:0.2,C:0.3);");

        Assert.Multiple(() =>
        {
            Assert.That(root.Children.Count, Is.EqualTo(3));
            Assert.That(root.Children[0].BranchLength, Is.EqualTo(0.1).Within(1e-9));
            Assert.That(root.Children[1].BranchLength, Is.EqualTo(0.2).Within(1e-9));
            Assert.That(root.Children[2].BranchLength, Is.EqualTo(0.3).Within(1e-9));
        });

        string written = PhylogeneticAnalyzer.ToNewick(root, includeBranchLengths: true);
        Assert.That(written, Is.EqualTo("(A:0.1,B:0.2,C:0.3);"));
    }

    #endregion

    #region Malformed Input (PHYLO-NEWICK-001: reject trailing garbage)

    [Test]
    [Description("MUST: ParseNewick throws on trailing garbage instead of silently ignoring it ('(A,B);extra')")]
    public void ParseNewick_TrailingGarbage_Throws()
    {
        var ex = Assert.Throws<FormatException>(() =>
            PhylogeneticAnalyzer.ParseNewick("(A,B);extra"));

        Assert.That(ex!.Message, Does.Contain("trailing").IgnoreCase,
            "Exception message should indicate unexpected trailing input");
    }

    [Test]
    [Description("MUST: ParseNewick throws on an extra ')' — unbalanced parentheses ('(A,B));').")]
    public void ParseNewick_ExtraCloseParen_Throws()
    {
        // Grammar: Internal → "(" BranchSet ")" Name. A surplus ')' is unconsumed input after
        // the root subtree, i.e. a malformed (unbalanced) tree. Must throw, not silently accept.
        Assert.Throws<FormatException>(() =>
            PhylogeneticAnalyzer.ParseNewick("(A,B));"));
    }

    [Test]
    [Description("MUST: ParseNewick throws on an unclosed '(' — unbalanced parentheses ('(A,B' / '(A,B;').")]
    public void ParseNewick_UnclosedParen_Throws()
    {
        // The Newick grammar requires the matching ')' (Internal → "(" BranchSet ")" Name).
        // An opening '(' with no closing ')' is a malformed tree. Previously this was silently
        // accepted as a complete "(A,B)" — a grammar violation and silent data corruption.
        Assert.Multiple(() =>
        {
            var ex1 = Assert.Throws<FormatException>(() =>
                PhylogeneticAnalyzer.ParseNewick("(A,B"));
            Assert.That(ex1!.Message, Does.Contain("unbalanced").IgnoreCase,
                "Message should indicate unbalanced parentheses");

            // Same defect even when a terminating ';' is present.
            Assert.Throws<FormatException>(() =>
                PhylogeneticAnalyzer.ParseNewick("(A,B;"));
        });
    }

    [Test]
    [Description("MUST: ParseNewick throws on a missing inner ')' that yields a degenerate single-child node ('((A,B);').")]
    public void ParseNewick_MissingInnerCloseParen_Throws()
    {
        // "((A,B);" has two '(' but only one ')'. Under the lenient old parser this produced a
        // degenerate single-child wrapper node "((A,B))" — wrong topology. The grammar rejects it.
        Assert.Throws<FormatException>(() =>
            PhylogeneticAnalyzer.ParseNewick("((A,B);"));
    }

    #endregion

    #region Regression: valid binary trees still parse after the reject-multifurcation fix

    [Test]
    [Description("REGRESSION: valid binary trees still parse identically after the multifurcation/trailing-garbage fix")]
    public void ParseNewick_ValidBinaryTrees_StillParse()
    {
        Assert.Multiple(() =>
        {
            // (A,B);
            var ab = PhylogeneticAnalyzer.ParseNewick("(A,B);");
            Assert.That(ab.Left!.Name, Is.EqualTo("A"));
            Assert.That(ab.Right!.Name, Is.EqualTo("B"));

            // (A:0.1,B:0.2);
            var abLen = PhylogeneticAnalyzer.ParseNewick("(A:0.1,B:0.2);");
            Assert.That(abLen.Left!.BranchLength, Is.EqualTo(0.1).Within(0.0001));
            Assert.That(abLen.Right!.BranchLength, Is.EqualTo(0.2).Within(0.0001));

            // ((A,B),(C,D));
            var nested = PhylogeneticAnalyzer.ParseNewick("((A,B),(C,D));");
            Assert.That(PhylogeneticAnalyzer.GetLeaves(nested).Count(), Is.EqualTo(4));
            Assert.That(nested.Left!.IsLeaf, Is.False);
            Assert.That(nested.Right!.IsLeaf, Is.False);

            // A;  (single leaf)
            var leaf = PhylogeneticAnalyzer.ParseNewick("A;");
            Assert.That(leaf.IsLeaf, Is.True);
            Assert.That(leaf.Name, Is.EqualTo("A"));
        });
    }

    [Test]
    [Description("REGRESSION: round-trip (parse(serialize(tree)) preserves topology + branch lengths) still holds after the fix")]
    public void ParseNewick_RoundTrip_StillPreservesTopologyAndBranchLengths()
    {
        // Arrange - a fully binary tree with named internal nodes and branch lengths.
        string input = "((A:0.1,B:0.2)AB:0.3,(C:0.4,D:0.5)CD:0.6)Root;";
        var tree = PhylogeneticAnalyzer.ParseNewick(input);

        // Act - round-trip: ToNewick → ParseNewick
        string newick = PhylogeneticAnalyzer.ToNewick(tree);
        var parsed = PhylogeneticAnalyzer.ParseNewick(newick);

        // Assert - topology (4 leaves) and branch lengths preserved.
        Assert.Multiple(() =>
        {
            Assert.That(PhylogeneticAnalyzer.GetLeaves(parsed).Count(), Is.EqualTo(4),
                "Leaf count must be preserved through round-trip");
            Assert.That(parsed.Left!.Left!.BranchLength, Is.EqualTo(0.1).Within(0.0001));
            Assert.That(parsed.Left!.Right!.BranchLength, Is.EqualTo(0.2).Within(0.0001));
            Assert.That(parsed.Left!.BranchLength, Is.EqualTo(0.3).Within(0.0001));
            Assert.That(parsed.Right!.Left!.BranchLength, Is.EqualTo(0.4).Within(0.0001));
            Assert.That(parsed.Right!.Right!.BranchLength, Is.EqualTo(0.5).Within(0.0001));
            Assert.That(parsed.Right!.BranchLength, Is.EqualTo(0.6).Within(0.0001));
        });
    }

    #endregion

    #region Whitespace between tokens (PHYLIP Newick spec; Biopython 1.88 oracle)

    // PHYLIP Newick spec (Felsenstein, evolution.genetics.washington.edu/phylip/newicktree.html):
    // blanks/tabs/newlines may occur between tokens; trees may span lines.
    // Expected values (leaf names, total branch length incl. root branch, root child count) are
    // Bio.Phylo.read(StringIO(s), "newick") of Biopython 1.88 (generator:
    // scratchpad/newick_ws_oracle.py; 150 random trees with random whitespace agreed with the C# parse).
    private static double TotalLength(PhylogeneticAnalyzer.PhyloNode n) =>
        n.BranchLength + n.Children.Sum(TotalLength);

    private static string Leaves(PhylogeneticAnalyzer.PhyloNode n) =>
        string.Join(",", PhylogeneticAnalyzer.GetLeaves(n).Select(l => l.Name));

    private static string Stripped(string raw) =>
        new string(raw.Where(c => c != ' ' && c != '\t' && c != '\r' && c != '\n').ToArray());

    private static readonly object[] BiopythonWhitespaceCases =
    {
        new object[] { "(A:1, (B:2,C:3):1);", "A,B,C", 7.0, 2 },
        new object[] { "(A:1,\n B:2,\n C:3);", "A,B,C", 6.0, 3 },
        new object[] { "( A : 1 , B : 2 ) ;", "A,B", 3.0, 2 },
        new object[] { "(A:1,B:2)\t;", "A,B", 3.0, 2 },
        new object[] { "(A:1,B:2)\r\n;\r\n", "A,B", 3.0, 2 },
        new object[] { "((A:1,B:2) :3,(C:4,D:5):6 ) ;", "A,B,C,D", 21.0, 2 },
        new object[] { "('x y':1,'it''s':2);", "x y,it's", 3.0, 2 },
        new object[] { "(A_1:1,B_2:2);", "A_1,B_2", 3.0, 2 },
        new object[] { "(A:1e-3 ,B: +2.5);", "A,B", 2.501, 2 },
        new object[] { "\n\n(A:0.5,\n(B:1.5,\nC:2.5):1.0,\nD:3);\n", "A,B,C,D", 8.5, 3 },
        new object[] { "(A,B ,C );", "A,B,C", 0.0, 3 },
        new object[] { "(A:1,B:2):0.5 ;", "A,B", 3.5, 2 },
    };

    [TestCaseSource(nameof(BiopythonWhitespaceCases))]
    [Description("MUST: whitespace between any tokens is accepted; result equals Biopython 1.88")]
    public void ParseNewick_WhitespaceBetweenTokens_MatchesBiopython(string input, string leaves, double total, int rootChildren)
    {
        var root = PhylogeneticAnalyzer.ParseNewick(input);
        Assert.Multiple(() =>
        {
            Assert.That(Leaves(root), Is.EqualTo(leaves));
            Assert.That(TotalLength(root), Is.EqualTo(total).Within(1e-12));
            Assert.That(root.Children.Count, Is.EqualTo(rootChildren));
        });
    }

    [TestCase("(A:1, (B:2,C:3):1);")]
    [TestCase("(A:1,\t(B:2,C:3):1);")]
    [TestCase("(A:1,\r\n(B:2,C:3):1);")]
    [TestCase("(A:1,\n(B:2,C:3):1);")]
    [Description("MUST: each whitespace kind (space, tab, CR, LF) is a separator before '('")]
    public void ParseNewick_EachWhitespaceKind_BeforeOpenParen(string input)
    {
        var root = PhylogeneticAnalyzer.ParseNewick(input);
        Assert.That(Leaves(root), Is.EqualTo("A,B,C"));
    }

    [Test]
    [Description("MUST: whitespace before/after ( , ) : ; and around labels and numbers equals the compact form")]
    public void ParseNewick_WhitespaceEverywhere_EqualsCompactForm()
    {
        var spaced = PhylogeneticAnalyzer.ParseNewick(" ( ( A : 0.1 , B : 0.2 ) E : 0.3 , C : 0.4 ) R : 0.5 ; ");
        var compact = PhylogeneticAnalyzer.ParseNewick("((A:0.1,B:0.2)E:0.3,C:0.4)R:0.5;");
        Assert.Multiple(() =>
        {
            Assert.That(PhylogeneticAnalyzer.ToNewick(spaced), Is.EqualTo(PhylogeneticAnalyzer.ToNewick(compact)));
            Assert.That(spaced.Name, Is.EqualTo("R"));
            Assert.That(spaced.BranchLength, Is.EqualTo(0.5));
            Assert.That(spaced.Children[0].Name, Is.EqualTo("E"));
        });
    }

    [Test]
    [Description("MUST: quoted label keeps inner blanks and metacharacters; '' is a literal quote (Olsen quoted_label)")]
    public void ParseNewick_QuotedLabel_KeepsInnerBlanksAndEscapes()
    {
        var root = PhylogeneticAnalyzer.ParseNewick("('a  b,(c):1':1, 'it''s' : 2);");
        Assert.That(Leaves(root), Is.EqualTo("a  b,(c):1,it's"));
    }

    [Test]
    [Description("MUST: unquoted label ends at whitespace; underscore is kept (Biopython 1.88)")]
    public void ParseNewick_UnquotedLabelEndsAtWhitespace_UnderscoreKept()
    {
        var root = PhylogeneticAnalyzer.ParseNewick("(Homo_sapiens\t:1,\nPan_troglodytes :2);");
        Assert.That(Leaves(root), Is.EqualTo("Homo_sapiens,Pan_troglodytes"));
    }

    [TestCase("(A:1,B:2")]
    [TestCase("( (A:1, B:2);")]
    [Description("MUST: unbalanced parentheses still throw FormatException with whitespace present")]
    public void ParseNewick_UnbalancedWithWhitespace_Throws(string input)
    {
        var ex = Assert.Throws<FormatException>(() => PhylogeneticAnalyzer.ParseNewick(input))!;
        Assert.That(ex.Message, Does.Contain("unbalanced parentheses"));
    }

    [TestCase("(A:1,B:2) garbage x;")]
    [TestCase("(A:1,B:2) ) ;")]
    [TestCase("(A B,C);")]
    [Description("MUST: trailing garbage (and a blank inside an unquoted label) still throw FormatException")]
    public void ParseNewick_TrailingGarbageWithWhitespace_Throws(string input)
    {
        Assert.Throws<FormatException>(() => PhylogeneticAnalyzer.ParseNewick(input));
    }

    [Test]
    [Description("MUST: unterminated quoted label throws FormatException")]
    public void ParseNewick_UnterminatedQuote_Throws()
    {
        Assert.Throws<FormatException>(() => PhylogeneticAnalyzer.ParseNewick("('A:1,B:2);"));
    }

    [Test]
    [Description("MUST: any nesting depth is read, with whitespace between parentheses (PHYLIP grammar has no depth limit)")]
    public void ParseNewick_DeepNesting_WithWhitespace_Parses()
    {
        const int depth = 5000;
        string deep = string.Concat(Enumerable.Repeat("( ", depth)) + "A" +
                      string.Concat(Enumerable.Repeat(" )", depth)) + ";";

        var tree = PhylogeneticAnalyzer.ParseNewick(deep);

        Assert.That(PhylogeneticAnalyzer.GetTreeDepth(tree), Is.EqualTo(depth));
        Assert.That(PhylogeneticAnalyzer.GetLeaves(tree).Single().Name, Is.EqualTo("A"));
    }

    // TargetScan 7 kit PCT_parameters/Tree.generic.txt (first subtree, raw: LF after each comma, no blanks).
    // Biopython 1.88: 4 leaves, total branch length 0.04315016.
    private const string TargetScanGenericRawExcerpt =
        "(((9606:0.00499585,\n9598:0.00495799):0.00169118,\n9595:0.0068548):0.00726644,\n9601:0.0173839);\n";

    // PCT_parameters/Tree.bin_01.txt first lines (raw, multi-line).
    private const string TargetScanBinRawExcerpt =
        "((((9606:0.004011,\n9598:0.00548785):0.00421085,\n9595:0.00420561):0.00738345,\n9601:0.0173839):0.00308363,\n61853:0.0261166);\n";

    [TestCase(TargetScanGenericRawExcerpt)]
    [TestCase(TargetScanBinRawExcerpt)]
    [Description("MUST: raw multi-line TargetScan tree text (Tree.generic / Tree.bin_NN kinds) parses equal to its whitespace-stripped form")]
    public void ParseNewick_TargetScanRawExcerpts_EqualStrippedForm(string raw)
    {
        var a = PhylogeneticAnalyzer.ParseNewick(raw);
        var b = PhylogeneticAnalyzer.ParseNewick(Stripped(raw));
        Assert.Multiple(() =>
        {
            Assert.That(Leaves(a), Is.EqualTo(Leaves(b)));
            Assert.That(TotalLength(a), Is.EqualTo(TotalLength(b)).Within(1e-12));
            Assert.That(PhylogeneticAnalyzer.GetLeaves(a).Count(), Is.GreaterThanOrEqualTo(4));
        });
    }

    // PCT_parameters/Tree.bin_01.txt, complete and raw (84 lines, 84 species). Biopython 1.88:
    // 84 leaves, total branch length 12.406137454.
    private const string TargetScanBin01Raw = @"((((((((((((((((9606:0.004011,
9598:0.00548785):0.00421085,
9595:0.00420561):0.00738345,
9601:0.0173839):0.00308363,
61853:0.0261166):0.0153816,
(((9544:0.00579397,
9541:0.00135107):0.00507929,
9557:0.0159939):0.00651994,
60711:0.0211527):0.0308647):0.0168375,
(9483:0.0287722,
27679:0.0282006):0.0432467):0.0635518,
30611:0.214672):0.0160949,
246437:0.237699):0.0137463,
(((43179:0.19295,
(51337:0.201652,
((79684:0.0991215,
(10029:0.0517547,
10036:0.0606729):0.029827):0.0307678,
(10090:0.07483,
10116:0.0764417):0.0659564):0.109254):0.0641651):0.027301,
(10181:0.0977639,
(10141:0.124063,
(34839:0.0708313,
10160:0.120963):0.0143806):0.0220224):0.126832):0.033751,
(9986:0.120566,
9978:0.189835):0.13925):0.0392648):0.0435588,
(((9823:0.152078,
((30538:0.0194633,
419612:0.018398):0.112528,
((9739:0.00883887,
9733:0.00977372):0.0594695,
(59538:0.0146747,
(9913:0.04802,
(9940:0.0124486,
9925:0.0154556):0.0226778):0.000493754):0.107692):0.0213164):0.00176269):0.0529095,
(((9796:0.087093,
9807:0.0682549):0.0445918,
(9685:0.112188,
(9615:0.101467,
(9669:0.098561,
(9646:0.0653356,
(9708:0.0336535,
9713:0.0280281):0.0283866):0.00470832):0.0139606):0.0188477):0.0653555):0.00861285,
((9402:0.00725208,
132908:0.0144228):0.122678,
((225400:0.0247071,
59463:0.0182822):0.0243191,
29078:0.0385308):0.0959853):0.042831):0.00502305):0.00905478,
(9365:0.240066,
(42254:0.238584,
143302:0.179091):0.0255468):0.0637411):0.0392947):0.0131075,
(((((9785:0.0687812,
28737:0.23315):0.00972317,
127582:0.0670721):0.024011,
(185453:0.147422,
9371:0.206074):0.0421832):0.002216,
1230840:0.14177):0.0620492,
9361:0.192446):0.0410187):0.0758266,
(13616:0.158057,
(9305:0.0883645,
9315:0.0883367):0.0100554):0.272713):0.00643345,
9258:0.43427):0.0604324,
(((((((345164:0.0357504,
8954:0.0420214):0.156104,
(((59894:0.149031,
((44394:0.0899586,
48883:0.0726105):0.0426818,
59729:0.126817):0.0259122):0.0201173,
181119:0.153095):0.0791255,
(13146:0.0896585,
(241585:0.0512277,
176014:0.0624011):0.0495787):0.0964529):0.0175122):0.0116039,
8932:0.209144):0.0249005,
(8839:0.12677,
(9031:0.126577,
9103:0.0590957):0.0661465):0.062461):0.0806016,
8496:0.278286):0.0496249,
((8469:0.072099,
8478:0.0749067):0.00497536,
(13735:0.062758,
55534:0.0698858):0.0535005):0.0647565):0.024098,
28377:0.366718):0.146068):0.0510899,
8364:0.411942):0.195744,
7897:0.195744);";

    // PCT_parameters/Tree.generic.txt, complete and raw. Biopython 1.88: 84 leaves, total 9.89025479.
    private const string TargetScanGenericRaw = @"((((((((((((((((9606:0.00499585,
9598:0.00495799):0.00169118,
9595:0.0068548):0.00726644,
9601:0.01438):0.00264255,
61853:0.0163769):0.00866557,
(((9544:0.00224454,
9541:0.00153395):0.00392156,
9557:0.00587647):0.00321705,
60711:0.00942422):0.0199544):0.0161769,
(9483:0.0259138,
27679:0.0252154):0.0271506):0.0507179,
30611:0.119074):0.0135805,
246437:0.146288):0.00404028,
(((43179:0.110208,
(51337:0.144468,
((79684:0.0847068,
(10029:0.0420399,
10036:0.0519269):0.0279928):0.0218229,
(10090:0.0665961,
10116:0.071058):0.0504907):0.09113):0.0443389):0.00598374,
(10181:0.0699138,
(10141:0.0928489,
(34839:0.0645495,
10160:0.0946493):0.0118436):0.0207285):0.0819817):0.0213003,
(9986:0.0861724,
9978:0.151779):0.0808953):0.0101199):0.0164517,
(((9823:0.0967319,
((30538:0.0129564,
419612:0.012261):0.0766054,
((9739:0.0048047,
9733:0.00411978):0.0447667,
(59538:0.013381,
(9913:0.0393482,
(9940:0.00983124,
9925:0.00936057):0.00521056):0.00138201):0.0874934):0.017295):0.00339817):0.0344725,
(((9796:0.06248,
9807:0.0481915):0.0269457,
(9685:0.0693434,
(9615:0.0694047,
(9669:0.0716547,
(9646:0.047416,
(9708:0.0202586,
9713:0.0181007):0.0216862):0.00346073):0.0156813):0.0163711):0.0404254):0.00366378,
((9402:0.00578926,
132908:0.00665817):0.0823818,
((225400:0.0216288,
59463:0.0125583):0.018399,
29078:0.0309993):0.0814742):0.0266462):0.00297636):0.00952314,
(9365:0.190979,
(42254:0.224939,
143302:0.127381):0.0130026):0.027719):0.0180202):0.0174562,
(((((9785:0.0703187,
28737:0.174966):0.00219937,
127582:0.059354):0.0128015,
(185453:0.113446,
9371:0.180843):0.0175555):0.0029463,
1230840:0.0916507):0.0434596,
9361:0.124776):0.00569609):0.189934,
(13616:0.10598,
(9305:0.0988548,
9315:0.0840992):0.0218996):0.165081):0.0570968,
9258:0.36127):0.100477,
(((((((345164:0.00402318,
8954:0.00403277):0.0703363,
(((59894:0.052886,
((44394:0.0431564,
48883:0.0238853):0.0262114,
59729:0.0489663):0.01375):0.00842165,
181119:0.0432801):0.112312,
(13146:0.0409543,
(241585:0.0360674,
176014:0.0485229):0.0242951):0.0539542):0.00910585):0.00459242,
8932:0.102404):0.0245048,
(8839:0.0853619,
(9031:0.037385,
9103:0.054545):0.0748031):0.0261718):0.169242,
8496:0.164068):0.020215,
((8469:0.0389926,
8478:0.0440587):0.027845,
(13735:0.0296269,
55534:0.068682):0.0804982):0.0712782):0.0670206,
28377:0.417098):0.0782704):0.0902822,
8364:0.758283):0.0671353,
7897:0.453833);";

    [TestCase(TargetScanBin01Raw, 12.406137454)]
    [TestCase(TargetScanGenericRaw, 9.89025479)]
    [Description("MUST: full raw TargetScan Tree.bin_01 / Tree.generic parse (84 leaves) with Biopython total branch length")]
    public void ParseNewick_TargetScanFullRawFiles_MatchBiopython(string raw, double total)
    {
        var a = PhylogeneticAnalyzer.ParseNewick(raw);
        var b = PhylogeneticAnalyzer.ParseNewick(Stripped(raw));
        Assert.Multiple(() =>
        {
            Assert.That(PhylogeneticAnalyzer.GetLeaves(a).Count(), Is.EqualTo(84));
            Assert.That(TotalLength(a), Is.EqualTo(total).Within(1e-8));
            Assert.That(Leaves(a), Is.EqualTo(Leaves(b)));
            Assert.That(TotalLength(a), Is.EqualTo(TotalLength(b)).Within(1e-12));
        });
    }

    #endregion

    #region Writer quoting, lossless lengths, comments, strict numbers (B16 review)

    private static PhylogeneticAnalyzer.PhyloNode Leaf(string name, double length) =>
        new(name) { BranchLength = length };

    // Quoting rules: Olsen newick_doc.html (quoted_label, '' escape, unquoted restrictions,
    // underscore = blank); the written strings were read back with the same names by Biopython 1.89
    // and scikit-bio 0.7.4.
    [TestCase("Homo sapiens", "('Homo sapiens':1,z:2);")]
    [TestCase("E. coli (K12)", "('E. coli (K12)':1,z:2);")]
    [TestCase("a,b", "('a,b':1,z:2);")]
    [TestCase("x:1;y", "('x:1;y':1,z:2);")]
    [TestCase("[x]", "('[x]':1,z:2);")]
    [TestCase("O'Brien", "('O''Brien':1,z:2);")]
    [TestCase("sp_1", "('sp_1':1,z:2);")]
    [TestCase("a\tb", "('a\tb':1,z:2);")]
    [TestCase("9|#%-.", "(9|#%-.:1,z:2);")]
    public void ToNewick_LabelNeedingQuotes_IsQuotedAndRoundTrips(string name, string expected)
    {
        var root = new PhylogeneticAnalyzer.PhyloNode { Children = { Leaf(name, 1), Leaf("z", 2) } };

        string written = PhylogeneticAnalyzer.ToNewick(root);

        Assert.Multiple(() =>
        {
            Assert.That(written, Is.EqualTo(expected));
            Assert.That(PhylogeneticAnalyzer.ParseNewick(written).Left!.Name, Is.EqualTo(name));
            Assert.That(PhylogeneticAnalyzer.ParseNewick(written, convertUnderscores: true).Left!.Name, Is.EqualTo(name));
        });
    }

    [Test]
    public void ToNewick_InternalLabelWithBlank_IsQuotedNotDropped()
    {
        // Biopython 1.89 writes the same clade label quoted: ((A,B)'Great apes',C);
        const string s = "((A:1,B:1)'Great apes':2,C:3)'root (x)';";

        Assert.That(PhylogeneticAnalyzer.ToNewick(PhylogeneticAnalyzer.ParseNewick(s)), Is.EqualTo(s));
    }

    [Test]
    public void BuildTree_InternalNodes_AreUnlabelled()
    {
        var tree = PhylogeneticAnalyzer.BuildTreeFromMatrix(
            new[] { "a", "b", "c" }, new double[,] { { 0, 2, 4 }, { 2, 0, 4 }, { 4, 4, 0 } });

        Assert.Multiple(() =>
        {
            Assert.That(tree.Root.Name, Is.Empty);
            Assert.That(PhylogeneticAnalyzer.ToNewick(tree.Root), Is.EqualTo("((a:1,b:1):1,c:2);"));
        });
    }

    // Lossless lengths: scikit-bio writes repr(float); "0.0000" (former F4) lost 1e-7 entirely.
    [Test]
    public void ToNewick_BranchLengths_RoundTripExactly()
    {
        var values = new[] { 1e-7, 0.123456789012345, 195713358.0, -0.4882177584220332, 1.0 / 3.0, 0.0 };
        var root = new PhylogeneticAnalyzer.PhyloNode();
        for (int i = 0; i < values.Length; i++)
            root.Children.Add(Leaf("t" + i, values[i]));

        var parsed = PhylogeneticAnalyzer.ParseNewick(PhylogeneticAnalyzer.ToNewick(root));

        Assert.That(parsed.Children.Select(c => c.BranchLength), Is.EqualTo(values));
    }

    [Test]
    public void ToNewick_RootBranchLength_IsKept()
    {
        // PHYLIP example form "...):0.10;"
        const string s = "(A:1,B:2):0.1;";
        var tree = PhylogeneticAnalyzer.ParseNewick(s);

        Assert.Multiple(() =>
        {
            Assert.That(PhylogeneticAnalyzer.ToNewick(tree), Is.EqualTo(s));
            Assert.That(PhylogeneticAnalyzer.ToNewick(tree, includeBranchLengths: false), Is.EqualTo("(A,B);"));
        });
    }

    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    public void ToNewick_NonFiniteBranchLength_Throws(double length)
    {
        var root = new PhylogeneticAnalyzer.PhyloNode { Children = { Leaf("A", length), Leaf("B", 1) } };

        Assert.Throws<ArgumentException>(() => PhylogeneticAnalyzer.ToNewick(root));
        Assert.That(PhylogeneticAnalyzer.ToNewick(root, includeBranchLengths: false), Is.EqualTo("(A,B);"));
    }

    // Olsen: "Comments are enclosed in square brackets and may appear anywhere newlines are
    // permitted"; nesting as PAUP / scikit-bio 0.7.4 (which reads the same tree).
    [TestCase("[c](A[x]:1,[y [nested]] B:[z]2)[w]R:0.5[t];[end]")]
    [TestCase("(A:1[&&NHX:S=human],B:2)R:0.5")]
    public void ParseNewick_Comments_AreSkipped(string s)
    {
        Assert.That(PhylogeneticAnalyzer.ToNewick(PhylogeneticAnalyzer.ParseNewick(s)),
            Is.EqualTo("(A:1,B:2)R:0.5;"));
    }

    [Test]
    public void ParseNewick_BracketInsideQuotedLabel_IsLiteral()
    {
        Assert.That(PhylogeneticAnalyzer.ParseNewick("('B [x]':2,C)[99];").Left!.Name, Is.EqualTo("B [x]"));
    }

    // PHYLIP newicktree.html: "an underscore character stands for a blank"; scikit-bio default
    // reads (a_b,'c_d')e_f as 'a b', 'c_d', 'e f'; Biopython keeps underscores (our default).
    [Test]
    public void ParseNewick_ConvertUnderscores_AppliesToUnquotedLabelsOnly()
    {
        const string s = "(a_b:1,'c_d':2)e_f;";
        var spec = PhylogeneticAnalyzer.ParseNewick(s, convertUnderscores: true);
        var kept = PhylogeneticAnalyzer.ParseNewick(s);

        Assert.Multiple(() =>
        {
            Assert.That(new[] { spec.Left!.Name, spec.Right!.Name, spec.Name }, Is.EqualTo(new[] { "a b", "c_d", "e f" }));
            Assert.That(spec.Taxa, Is.EqualTo(new[] { "a b", "c_d" }));
            Assert.That(new[] { kept.Left!.Name, kept.Right!.Name, kept.Name }, Is.EqualTo(new[] { "a_b", "c_d", "e_f" }));
        });
    }

    // scikit-bio 0.7.4 raises NewickFormatError for each of these (1e999: it yields inf,
    // which Newick cannot express). Formerly read silently as length 0.
    [TestCase("(A:abc,B);")]
    [TestCase("(A:,B);")]
    [TestCase("(A:1.2.3,B);")]
    [TestCase("(A:1e,B);")]
    [TestCase("(A:NaN,B);")]
    [TestCase("(A:1e999,B);")]
    [TestCase("(A,B):x;")]
    [TestCase("(A[x,B);")]
    [TestCase("(A,B);[x")]
    public void ParseNewick_MalformedLengthOrComment_Throws(string s)
    {
        Assert.Throws<FormatException>(() => PhylogeneticAnalyzer.ParseNewick(s));
    }

    #endregion
    #region Branch-length strictness (B13 F56 for B16; review request 4b)

    // Felsenstein: a branch length is "a real number, with or without decimal point ... preceded by a colon";
    // Olsen: branch_length ==> signed_number | unsigned_number. Biopython 1.88 does not reject these
    // (it drops the ':' or splits "1.2.3" into 1.2 + label ".3"), so the grammar is the oracle here.
    [TestCase("(A:1.2.3,B:e);")]
    [TestCase("(A:,B);")]
    [TestCase("(A:e,B);")]
    [TestCase("(A:1e,B);")]
    [TestCase("(A:.,B);")]
    [TestCase("(A:-,B);")]
    [TestCase("(A:--1,B);")]
    [TestCase("(A::1,B);")]
    [TestCase("(A:abc,B);")]
    [TestCase("(A,B:);")]
    [TestCase("((A,B):x,C);")]
    [TestCase("(A,B):;")]
    [TestCase("(A,B)R: ;")]
    [TestCase("A:;")]
    public void ParseNewick_MalformedBranchLength_Throws(string newick)
    {
        var ex = Assert.Throws<FormatException>(() => PhylogeneticAnalyzer.ParseNewick(newick));
        Assert.That(ex!.Message, Does.Contain("branch length"));
    }

    // Values equal to Biopython 1.88 Phylo.read; "1.", which Biopython's regex splits, stays accepted as before.
    [TestCase("1", 1.0)]
    [TestCase("+1", 1.0)]
    [TestCase("-2.5E+2", -250.0)]
    [TestCase("1e-3", 0.001)]
    [TestCase(".5", 0.5)]
    [TestCase("1.", 1.0)]
    [TestCase("  7.25 ", 7.25)]
    [TestCase("\r\n\t3", 3.0)]
    public void ParseNewick_ValidBranchLengthForms_Unchanged(string token, double expected)
    {
        var node = PhylogeneticAnalyzer.ParseNewick($"('a b':{token},B):{token};");

        Assert.Multiple(() =>
        {
            Assert.That(node.Children[0].Name, Is.EqualTo("a b"));
            Assert.That(node.Children[0].BranchLength, Is.EqualTo(expected));
            Assert.That(node.BranchLength, Is.EqualTo(expected));
        });
    }

    #endregion

    [Test]
    public void ParseNewick_DistinguishesAMissingBranchLengthFromZero()
    {
        var root = PhylogeneticAnalyzer.ParseNewick("(A:0,B,(C:1.5,D));");
        var nodes = root.Children;

        NUnit.Framework.Assert.Multiple(() =>
        {
            Assert.That(nodes[0].HasBranchLength, Is.True, "A:0 is an explicit zero");
            Assert.That(nodes[0].BranchLength, Is.Zero);
            Assert.That(nodes[1].HasBranchLength, Is.False, "B has no length");
            Assert.That(nodes[1].BranchLength, Is.Zero);
            Assert.That(nodes[2].HasBranchLength, Is.False);
            Assert.That(nodes[2].Children[0].HasBranchLength, Is.True);
            Assert.That(root.HasBranchLength, Is.False);
        });
    }
}
