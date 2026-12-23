# Newick Format

| Field | Value |
|-------|-------|
| Algorithm Group | Phylogenetics |
| Test Unit ID | PHYLO-NEWICK-001 |
| Related Projects | N/A |
| Implementation Status | Complete |
| Last Reviewed | 2026-12-23 |

## 1. Overview

The Newick format is a compact text representation for phylogenetic trees. In this repository it appears as both a serializer (`ToNewick`) and a parser (`ParseNewick`) for the `PhyloNode` tree type. The implementation supports the core parenthesized tree grammar, internal names when they are valid unquoted labels, optional branch lengths, root branch lengths, quoted labels, comments and lossless invariant-culture numeric formatting. `ParseNewick` accepts blanks/tabs/CR/LF and nested `[...]` comments between all tokens (multi-line trees; PHYLIP/Olsen) and single-quoted labels (`''` = literal quote); unquoted labels end at whitespace; underscores are kept unless `convertUnderscores` is requested.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Newick, also called the New Hampshire format, is a standard text serialization for rooted or unrooted phylogenetic trees. Its governing logic is grammatical rather than biological: a tree is represented as recursively nested subtrees, optionally annotated with labels and branch lengths.

### 2.2 Core Model

The repository follows the basic Olsen-style grammar summarized in the original document:

```text
Tree      -> Subtree ";"
Subtree   -> Leaf | Internal
Leaf      -> Name
Internal  -> "(" BranchSet ")" Name
BranchSet -> Branch | Branch "," BranchSet
Branch    -> Subtree Length
Name      -> empty | string
Length    -> empty | ":" number
```

Serializer and parser both rely on the same core constructs: parentheses for internal nodes, commas for sibling separation, optional labels after a subtree, and branch lengths introduced by `:`.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `ToNewick` output ends with `;` | The serializer appends a semicolon after recursive traversal |
| INV-02 | Branch lengths are rendered with `.` as decimal separator | The serializer uses `CultureInfo.InvariantCulture` |
| INV-03 | Every non-empty leaf and internal label reads back unchanged | The serializer single-quotes labels that are not valid unquoted labels |
| INV-04 | `ParseNewick` accepts an optional root branch length after the main subtree | The parser checks for `:` after parsing the root subtree |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `[ToNewick] node` | `PhyloNode` | required | Root node of the tree to serialize | `null` returns an empty string |
| `[ToNewick] includeBranchLengths` | `bool` | `true` | Whether child branch lengths are emitted | Applies to non-root edges |
| `[ParseNewick] newick` | `string` | required | Newick-formatted tree string | Null, empty, or whitespace-only input throws `ArgumentException` |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `[ToNewick] return value` | `string` | Serialized Newick string ending with `;` |
| `[ParseNewick] return value` | `PhyloNode` | Parsed (possibly multifurcating) tree |

### 3.3 Preconditions and Validation

The parser trims the input and accepts one tree with an optional terminating `;`. Trees are N-ary (`PhyloNode.Children`). Between tokens, whitespace (space, tab, CR, LF) and square-bracket comments (nested allowed) are skipped (Olsen: comments "may appear anywhere newlines are permitted"). Single-quoted labels are read verbatim with `''` = quote; unquoted labels end at whitespace or a structural character. `ParseNewick(newick, convertUnderscores: true)` turns underscores in unquoted labels into blanks (PHYLIP, Olsen, scikit-bio default); the one-argument overload keeps them (Biopython). `FormatException` is thrown for unbalanced parentheses, trailing input, an unterminated quoted label or comment, a `:` not followed by a finite number, or nesting deeper than `MaxParseDepth` (1000, a stack-safety guard); `ArgumentException` for empty input. `ToNewick` throws `ArgumentException` for a NaN or infinite branch length it would have to write.

## 4. Algorithm

### 4.1 High-Level Steps

1. For serialization, return an empty string when the root node is `null`.
2. Traverse the tree recursively; write internal nodes as `(child,child,...)`, each child followed by `:length` when lengths are requested.
3. After a leaf or a `)`, write the node label, single-quoting it (`'` doubled) if it contains whitespace, `( ) [ ] ' : ; ,` or `_`.
4. Write the root's length only when non-zero, then `;`.
5. Parse by recursive descent over `(`, `,`, `)`, labels and branch lengths, skipping whitespace and comments between tokens.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

Branch lengths are written with `ToString("R", CultureInfo.InvariantCulture)` (shortest text that parses back to the same double, e.g. `0.1`, `1E-07`) and read with `double.TryParse` (invariant culture); non-finite values are rejected. Internal nodes of `BuildTree` results carry no label (their taxa are in `PhyloNode.Taxa`).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `ToNewick` | `O(n)` | `O(h)` | `n` = number of nodes, `h` = recursion depth |
| `ParseNewick` | `O(n)` | `O(h)` | `n` = input length, `h` = parse-tree depth |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [PhylogeneticAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Phylogenetics/PhylogeneticAnalyzer.cs)

- `PhylogeneticAnalyzer.ToNewick(PhyloNode, bool)`: Serializes a `PhyloNode` tree to Newick text.
- `PhylogeneticAnalyzer.ParseNewick(string)`: Parses a Newick string into a `PhyloNode` tree.

### 5.2 Current Behavior

`ToNewick` and `ParseNewick` handle multifurcations, leaf and internal labels (quoted when required), root branch length and lossless numbers. Cross-checked on 1000 random trees with adversarial labels and lengths (B16 review, 2026-12-23): C# write to C# read 1000/1000 (both underscore modes); C# write to Biopython 1.89 1000/1000 and Biopython write to C# 1000/1000 when labels do not start/end with `'` or contain `''`; C# write to scikit-bio 0.7.4 1000/1000 when labels are not substrings of `(,):` or `;`; scikit-bio write to C# (`convertUnderscores: true`) 1000/1000 for labels without `'`. The excluded cases are defects of those readers/writers (Biopython's `''` handling; scikit-bio drops such quoted labels and writes `'` unquoted).

### 5.3 Conformance to Theory / Spec

**Implemented:** Olsen/PHYLIP tree grammar with multifurcations; quoted and unquoted labels; underscore-as-blank (opt-in on reading; writer quotes `_` so it stays literal); comments; optional branch lengths including the root's.

**Deviations:** by default unquoted underscores are kept (Biopython convention) rather than converted. Comments (including NHX annotations) are discarded, not stored. A missing final `;` and stray `]` or `'` inside an unquoted label are tolerated on reading.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| `ToNewick(null)` | Returns an empty string | Explicit null branch |
| Empty or whitespace-only input | `ArgumentException` | No tree text |
| `"(A:1, (B:2,C:3):1);"` | Accepted (F52) | PHYLIP Newick spec |
| Leaf named `Homo sapiens` / `a,b` | Written `'Homo sapiens'` / `'a,b'` | Olsen label restrictions |
| `[comment]` between tokens | Skipped | Olsen |
| `(A:abc,B)`, `(A:,B)` | `FormatException` | branch_length must be a number (scikit-bio raises too) |
| Root length `(A,B):0.1;` | Parsed and written back | Olsen `tree` production |

### 6.2 Limitations

One tree per call; comments are not preserved; nesting depth is capped at 1000 (recursive descent).

## 7. Examples and Related Material

- [PHYLO-NEWICK-001](../../../tests/TestSpecs/PHYLO-NEWICK-001.md) documents the repository's Newick-format test specification.

## 8. References

1. Wikipedia contributors. Newick format. Wikipedia. https://en.wikipedia.org/wiki/Newick_format
2. Felsenstein, J. The Newick tree format. https://phylipweb.github.io/phylip/newicktree.html
3. Olsen, G. 1990. Interpretation of Newick's 8:45 Tree Format.

